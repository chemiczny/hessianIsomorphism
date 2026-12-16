#!/usr/bin/env python3
"""Compare the original function, hessopt and FORM's code optimization (#optimize).

FORM (https://github.com/vermaseren/form) is not a Python dependency. Download a release binary and
pass its path with ``--form``. Requires ``pip install -e ".[compare]"`` (sympy is used to read the C++
into exact expressions). Run from the repo root::

    .venv/bin/python benchmarks/compare_form.py --form /path/to/form --levels O1,O2 \\
        tests/data/d2_ee_ppss_AC.ey.cpp

How a function is handed to FORM (the setup that was benchmarked, see README):

- The body is read into SymPy with exact rational literals. Intermediate variables are substituted,
  except the same frozen variables hessopt uses (``xAB..zCD, xP..zQ, p, q``). These stay symbols and
  are computed at the top of the generated function from the original C statements.
- Non-polynomial operations (exp, sqrt, division by an expression, fractional powers) become atoms.
  An atom's level is 1 + the maximum level of the atoms in its argument. The arguments of all atoms of
  one level are optimized jointly in one FORM run, with a bracket marker per argument. The last run
  optimizes all outputs jointly. FORM expands every polynomial it is given; that is how it works.
- FORM's C output (``Format C``, extra symbols as arrays) is translated back: ``_ +=`` continuation
  lines are joined, small integer ``pow`` calls are expanded, and integer literals become doubles.

Every variant is checked against the original at random points (``benchmark.py`` driver).
"""

import argparse
import contextlib
import io
import json
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import sympy

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402

DEFAULT_FLAGS = ["-O0 -ffast-math", "-O2", "-O3 -ffast-math"]
ARRAY_LEN = 16  # length of the input array (bs) in the benchmark driver
POW = re.compile(r"pow\(([^(),]+),(-?\d+)\)")


# ---------------------------------------------------------------------------------------------- input
def read_function(text, function, frozen):
    """Return (outputs {lhs: expr}, C statements needed to compute the frozen variables)."""
    body = benchmark.extract_function(text, function.name, "unused")
    body = body[body.index("{") + 1:body.rindex("}")]
    body = re.sub(r"//[^\n]*", "", body)

    def to_python(expr):
        expr = expr.replace("std::pow", "pow").replace("std::exp", "exp").replace("std::sqrt", "sqrt")
        expr = re.sub(r"\bbs\[(\d+)\]", r"bs\1", expr)  # FORM names cannot contain '_'
        return re.sub(r"(?<![\w.])(\d+\.\d*(?:[eE][-+]?\d+)?)", r"R('\1')", expr)

    namespace = {"pow": sympy.Pow, "exp": sympy.exp, "sqrt": sympy.sqrt, "R": sympy.Rational,
                 "Pi": sympy.Symbol("Pi")}
    for arg in function.arguments:
        if arg.name not in function.outputs and "*" not in arg.type:
            namespace[arg.name] = sympy.Symbol(arg.name)
    for i in range(ARRAY_LEN):
        namespace[f"bs{i}"] = sympy.Symbol(f"bs{i}")

    outputs = defaultdict(lambda: sympy.Integer(0))
    frozen_statements, c_definitions = [], {}
    for statement in body.split(";"):
        statement = " ".join(statement.split())
        if "=" not in statement:
            continue
        if "+=" in statement:
            lhs, rhs = statement.split("+=")
            outputs[lhs.replace(" ", "")] += eval(to_python(rhs), {}, namespace)
            continue
        lhs, rhs = statement.split("=", 1)
        lhs = lhs.split()[-1]
        if lhs in frozen:
            frozen_statements.append(statement)
            namespace[lhs] = sympy.Symbol(lhs)
            continue
        value = eval(to_python(rhs), {}, namespace)
        if re.match(r"\w+\[", lhs):
            outputs[lhs.replace(" ", "")] = value
        else:
            namespace[lhs] = value
            c_definitions[lhs] = statement

    prelude, seen = [], set()

    def need(statement):
        for ident in re.findall(r"\b[A-Za-z_]\w*\b", statement.split("=", 1)[1]):
            if ident in c_definitions and ident not in seen:
                seen.add(ident)
                need(c_definitions[ident])
                prelude.append(c_definitions[ident])

    for statement in frozen_statements:
        need(statement)
        prelude.append(statement)
    return dict(outputs), prelude


class Atomizer:
    """Replace non-polynomial sub-expressions by atom symbols A0, A1, ... with levels."""

    def __init__(self):
        self.atoms = {}        # symbol -> (kind, argument, level, extra)
        self.by_signature = {}
        self.memo = {}

    def level_of(self, expr):
        return max([self.atoms[s][2] for s in expr.free_symbols if s in self.atoms] or [0])

    def make(self, kind, argument, extra=None):
        signature = (kind, argument, extra)
        if signature not in self.by_signature:
            symbol = sympy.Symbol(f"A{len(self.atoms)}")
            self.atoms[symbol] = (kind, argument, self.level_of(argument) + 1, extra)
            self.by_signature[signature] = symbol
        return self.by_signature[signature]

    def __call__(self, expr):
        if expr in self.memo:
            return self.memo[expr]
        if expr.is_Symbol or expr.is_Number:
            result = expr
        elif isinstance(expr, sympy.exp):
            result = self.make("exp", self(expr.args[0]))
        elif expr.is_Pow:
            base, exponent = expr.args
            base = self(base)
            if exponent.is_Integer and exponent > 0:
                result = base ** exponent
            elif exponent.is_Integer and base.is_Symbol:
                result = base ** exponent  # FORM handles negative powers of symbols
            elif exponent.is_Integer:
                result = self.make("den", base) ** (-exponent)
            else:
                result = self.make("pow", base, exponent)
        elif expr.is_Add or expr.is_Mul:
            result = expr.func(*[self(arg) for arg in expr.args])
        else:
            raise ValueError(f"unsupported node {expr.func}")
        self.memo[expr] = result
        return result


# ----------------------------------------------------------------------------------------------- FORM
def split_top_level(s):
    s = s.strip()
    terms, depth, current, sign = [], 0, "", "+"
    if s and s[0] in "+-":
        sign, s = s[0], s[1:]
    for ch in s:
        depth += (ch == "(") - (ch == ")")
        if depth == 0 and ch in "+-" and current.strip() and not current.rstrip().endswith(("*", "/", "e", "(")):
            terms.append((sign, current.strip()))
            sign, current = ch, ""
            continue
        current += ch
    if current.strip():
        terms.append((sign, current.strip()))
    return terms


def split_factors(term):
    factors, depth, current = [], 0, ""
    for ch in term:
        depth += (ch == "(") - (ch == ")")
        if ch == "*" and depth == 0:
            factors.append(current)
            current = ""
        else:
            current += ch
    factors.append(current)
    return [f.strip() for f in factors if f.strip()]


def run_form(form_binary, level, expressions, workdir, tag):
    """Optimize the expressions jointly. Returns (C statements, rhs per expression, array size, seconds)."""
    symbols = sorted({str(s) for e in expressions for s in e.free_symbols} | {"Pi"})
    markers = [f"MRK{i}" for i in range(len(expressions))]
    terms = "\n".join(f"  + {m}*({sympy.sstr(e, order='none').replace('**', '^')})"
                      for m, e in zip(markers, expressions))
    (workdir / f"{tag}.frm").write_text(f"""#-
Off Statistics;
Symbols {",".join(symbols)};
Symbols {",".join(markers)};
Local E =
{terms};
Bracket {",".join(markers)};
.sort
Format C;
Format {level};
ExtraSymbols,array,Z;
#optimize E
#write <{tag}.out> "%O"
#write <{tag}.out> "E = %E;", E
#write <{tag}.out> "MAXVAR `optimmaxvar_'"
.end
""")
    out = workdir / f"{tag}.out"
    out.unlink(missing_ok=True)
    start = time.perf_counter()
    subprocess.run([form_binary, "-q", f"{tag}.frm"], cwd=workdir, check=True, capture_output=True)
    seconds = time.perf_counter() - start

    result = out.read_text()
    # FORM splits long C statements: "x = a + b;\n _ += c;" means "x = a + b + c;"
    result = re.sub(r";\s*_ \+=\s*", " + ", result)
    result = re.sub(r"\+\s*\+", "+", result)
    result = re.sub(r"\+\s*-", "-", result)
    size = int(re.search(r"MAXVAR (\d+)", result)[1]) + 1
    code, final = result.split("E = ", 1)
    rhs = {m: [] for m in markers}
    for sign, term in split_top_level(final.split(";")[0]):
        marker = re.search(r"MRK\d+", term)[0]
        rest = "*".join(f for f in split_factors(term) if f != marker) or "1"
        rhs[marker].append(f"{sign} ({rest})")
    statements = [line.strip() for line in code.strip().split("\n") if line.strip()]
    return statements, [" ".join(rhs[m]) or "0" for m in markers], size, seconds


def to_c(s, prefix):
    s = s.replace("Z[", prefix + "[")

    def expand_pow(m):
        base, n = m[1].strip(), int(m[2])
        product = "*".join([f"({base})"] * abs(n)) if n else "1.0"
        return product if n > 0 else f"(1.0/({product}))"

    s = POW.sub(expand_pow, s)
    s = re.sub(r"\bbs(\d+)\b", r"bs[\1]", s)
    return re.sub(r"(?<![\w.\]\[])(\d+)(?![\w.\[\]])", r"\1.", s)  # no integer division in C


def form_function(text, function, form_binary, level, workdir):
    outputs, prelude = read_function(text, function, set(benchmark.DEFAULT_FROZEN))
    keys = list(outputs)
    atomize = Atomizer()
    atomized = [atomize(outputs[k]) for k in keys]
    max_level = max([a[2] for a in atomize.atoms.values()] or [0])

    arrays, lines, seconds = [], [], 0.0
    for lvl in range(1, max_level + 1):
        symbols = [s for s, a in atomize.atoms.items() if a[2] == lvl]
        statements, rhs, size, sec = run_form(form_binary, level, [atomize.atoms[s][1] for s in symbols],
                                              workdir, f"level{lvl}")
        seconds += sec
        prefix = f"Z{lvl}"
        arrays.append(f"    double {prefix}[{size}];")
        lines += ["    " + to_c(st, prefix) for st in statements]
        for symbol, r in zip(symbols, rhs):
            kind, _, _, extra = atomize.atoms[symbol]
            r = to_c(r, prefix)
            if kind == "exp":
                value = f"std::exp({r})"
            elif kind == "den":
                value = f"1.0/({r})"
            else:
                value = f"std::pow({r}, {float(extra)!r})"
            lines.append(f"    const double {symbol} = {value};")

    statements, rhs, size, sec = run_form(form_binary, level, atomized, workdir, "outputs")
    seconds += sec
    arrays.append(f"    double Zo[{size}];")
    lines += ["    " + to_c(st, "Zo") for st in statements]
    lines += [f"    {key} += {to_c(r, 'Zo')};" for key, r in zip(keys, rhs)]

    signature = text[text.index("void " + function.name):]
    signature = signature[:signature.index("{")].replace("void " + function.name, "void optimized_impl", 1)
    body = ["    " + st + ";" for st in prelude] + arrays + lines
    return signature + "{\n" + "\n".join(body) + "\n}\n", seconds


# ------------------------------------------------------------------------------------------ benchmark
def compare_file(path, args):
    workdir = Path(args.workdir) / ("compare_form_" + path.name.replace(".ey.cpp", ""))
    workdir.mkdir(parents=True, exist_ok=True)
    text = path.read_text()

    start = time.perf_counter()
    parser = CppParser(str(path), variables_to_freeze=set(benchmark.DEFAULT_FROZEN))
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
    seconds = {"hessopt": time.perf_counter() - start}
    function = parser.function
    buffer = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()):
        function.write_function_from_graph("optimized_impl", buffer)
    sources = {"reference": benchmark.extract_function(text, function.name, "reference_impl"),
               "hessopt": buffer.getvalue()}
    for level in args.levels:
        print(f"... {path.name}: FORM {level}", file=sys.stderr)
        sources[f"form_{level}"], seconds[f"form_{level}"] = form_function(text, function, args.form, level, workdir)

    for variant, code in sources.items():
        (workdir / f"{variant}.cpp").write_text(benchmark.HEADER + code)
    (workdir / "driver.cpp").write_text(
        benchmark.generate_driver(benchmark.classify_arguments(function), benchmark.output_sizes(function)))
    subprocess.run(["g++", "-O2", "-c", str(workdir / "driver.cpp"), "-o", str(workdir / "driver.o")], check=True)

    variants = [v for v in sources if v != "reference"]
    result = {"file": path.name, "seconds": {k: round(v, 1) for k, v in seconds.items()},
              "ops": {v: benchmark.count_ops(code) for v, code in sources.items()}, "runs": []}
    for flags in args.flags:
        row = {"flags": flags, "us": {}, "failures": {}, "compile_seconds": {}}
        benchmark.compile_object(workdir / "reference.cpp", workdir / "reference.o", flags)
        for variant in variants:
            row["compile_seconds"][variant] = round(benchmark.compile_object(
                workdir / f"{variant}.cpp", workdir / f"{variant}.o", flags), 1)
            executable = workdir / f"driver_{variant}"
            subprocess.run(["g++", str(workdir / "driver.o"), str(workdir / "reference.o"),
                            str(workdir / f"{variant}.o"), "-o", str(executable)], check=True)
            run = json.loads(subprocess.run([str(executable), str(args.points)], check=True,
                                            capture_output=True, text=True).stdout)
            row["us"][variant] = run["optimized_us"]
            row["failures"][variant] = run["failures"]
            row["us"].setdefault("reference", run["reference_us"])
        result["runs"].append(row)
    return result


def print_report(results):
    for r in results:
        variants = list(r["ops"])
        print(f"\n## {r['file']}  (generation seconds: {r['seconds']})")
        print("| variant | * | / | + | - | pow |")
        print("|---|---|---|---|---|---|")
        for variant, ops in r["ops"].items():
            print(f"| {variant} | {ops['*']} | {ops['/']} | {ops['+']} | {ops['-']} | {ops['pow']} |")
        print("\n| flags | " + " | ".join(variants) + " |")
        print("|---|" + "---|" * len(variants))
        for row in r["runs"]:
            fastest = min(row["us"][v] for v in variants if v != "reference")
            cells = []
            for v in variants:
                cell = f"{row['us'][v]:.2f}"
                if v != "reference" and row["us"][v] == fastest:
                    cell = f"**{cell}**"
                if row["failures"].get(v):
                    cell += f" FAIL({row['failures'][v]})"
                cells.append(cell)
            print(f"| `{row['flags']}` | " + " | ".join(cells) + " |")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--form", required=True, help="path to the FORM binary")
    parser.add_argument("--levels", default="O1,O2",
                        help="comma-separated FORM optimization levels (O2-O4 scale ~cubically; see README)")
    parser.add_argument("--flags", action="append", help="compiler flags (repeatable)")
    parser.add_argument("--points", type=int, default=1024)
    parser.add_argument("--workdir", default=str(REPO_ROOT / "benchmarks" / "build"))
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    args.levels = args.levels.split(",")
    args.flags = args.flags or DEFAULT_FLAGS
    args.form = str(Path(args.form).resolve())

    results = [compare_file(path.resolve(), args) for path in args.files]
    print_report(results)
    if args.json:
        args.json.write_text(json.dumps(results, indent=2))
    if any(f for r in results for row in r["runs"] for f in row["failures"].values()):
        sys.exit("correctness check FAILED")


if __name__ == "__main__":
    main()
