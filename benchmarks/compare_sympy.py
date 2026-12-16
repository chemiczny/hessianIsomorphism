#!/usr/bin/env python3
"""Compare the original function, hessopt and sympy.cse on automateusz inputs.

For each input file:

- **hessopt**: the standard ``CppParser`` procedure (as in ``benchmark.py``);
- **sympy.cse**: the function body is turned into SymPy expressions (definitions substituted,
  *not* expanded), ``sympy.cse`` runs over all outputs at once, and C code is generated with
  small integer powers expanded into multiplications (otherwise SymPy emits ``pow()`` calls);
- all three are compiled as separate translation units and compared with the
  ``benchmark.py`` driver (correctness at random points, median timing).

Requires ``pip install -e ".[compare]"`` (sympy). Run from the repo root::

    .venv/bin/python benchmarks/compare_sympy.py \\
        testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_ppps_AA.ey.cpp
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
from sympy.codegen.rewriting import create_expand_pow_optimization, optimize

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402

DEFAULT_FLAGS = ["-O0 -ffast-math", "-O2", "-O3 -ffast-math"]
VARIANTS = ["reference", "hessopt", "sympy"]
ARRAY_LEN = 16  # length of the input array (bs) in the benchmark driver


def sympy_function(text, function):
    """Return (C++ source of the sympy.cse version, timings)."""
    body = benchmark.extract_function(text, function.name, "unused")
    body = body[body.index("{") + 1:body.rindex("}")]
    body = re.sub(r"//[^\n]*", "", body)  # comments would glue onto the next statement

    def to_python(expr):
        expr = expr.replace("std::pow", "pow").replace("std::exp", "exp").replace("std::sqrt", "sqrt")
        return re.sub(r"\bbs\[(\d+)\]", r"bs_\1", expr)

    namespace = {"pow": sympy.Pow, "exp": sympy.exp, "sqrt": sympy.sqrt, "Pi": sympy.Symbol("Pi", positive=True)}
    for arg in function.arguments:
        if arg.name not in function.outputs:
            namespace[arg.name] = sympy.Symbol(arg.name, real=True)
    for i in range(ARRAY_LEN):
        namespace[f"bs_{i}"] = sympy.Symbol(f"bs_{i}", real=True)

    timings = {}
    start = time.perf_counter()
    outputs = defaultdict(lambda: sympy.Integer(0))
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
        value = eval(to_python(rhs), {}, namespace)
        if re.match(r"\w+\[", lhs):
            outputs[lhs.replace(" ", "")] = value
        else:
            namespace[lhs] = value
    timings["sympy_parse"] = time.perf_counter() - start

    start = time.perf_counter()
    keys = list(outputs)
    replacements, reduced = sympy.cse([outputs[key] for key in keys])
    timings["sympy_cse"] = time.perf_counter() - start

    expand_pow = create_expand_pow_optimization(6)
    signature = text[text.index("void " + function.name):]
    signature = signature[:signature.index("{")].replace("void " + function.name, "void optimized_impl", 1)
    lines = [signature + "{"]
    lines += [f"    const double {symbol} = {sympy.ccode(optimize(expr, [expand_pow]))};"
              for symbol, expr in replacements]
    lines += [f"    {key} += {sympy.ccode(optimize(expr, [expand_pow]))};" for key, expr in zip(keys, reduced)]
    lines.append("}")
    return re.sub(r"\bbs_(\d+)\b", r"bs[\1]", "\n".join(lines) + "\n"), timings


def compare_file(path, args):
    workdir = Path(args.workdir) / ("compare_" + path.name.replace(".ey.cpp", ""))
    workdir.mkdir(parents=True, exist_ok=True)
    text = path.read_text()

    start = time.perf_counter()
    parser = CppParser(str(path), variables_to_freeze=set(benchmark.DEFAULT_FROZEN))
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
    timings = {"hessopt": time.perf_counter() - start}
    function = parser.function

    sympy_cpp, sympy_timings = sympy_function(text, function)
    timings.update(sympy_timings)

    buffer = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()):
        function.write_function_from_graph("optimized_impl", buffer)
    sources = {
        "reference": benchmark.extract_function(text, function.name, "reference_impl"),
        "hessopt": buffer.getvalue(),
        "sympy": sympy_cpp,
    }
    for variant, code in sources.items():
        (workdir / f"{variant}.cpp").write_text(benchmark.HEADER + code)
    (workdir / "driver.cpp").write_text(
        benchmark.generate_driver(benchmark.classify_arguments(function), benchmark.output_sizes(function)))
    subprocess.run(["g++", "-O2", "-c", str(workdir / "driver.cpp"), "-o", str(workdir / "driver.o")], check=True)

    result = {"file": path.name, "seconds": {k: round(v, 1) for k, v in timings.items()},
              "ops": {variant: benchmark.count_ops(code) for variant, code in sources.items()}, "runs": []}
    for flags in args.flags:
        row = {"flags": flags, "compile_seconds": {}}
        for variant in VARIANTS:
            row["compile_seconds"][variant] = round(benchmark.compile_object(
                workdir / f"{variant}.cpp", workdir / f"{variant}.o", flags), 1)
        for variant in ["hessopt", "sympy"]:
            executable = workdir / f"driver_{variant}"
            subprocess.run(["g++", str(workdir / "driver.o"), str(workdir / "reference.o"),
                            str(workdir / f"{variant}.o"), "-o", str(executable)], check=True)
            run = json.loads(subprocess.run([str(executable), str(args.points)], check=True,
                                            capture_output=True, text=True).stdout)
            row[variant] = {key: run[key] for key in ("failures", "compared", "max_rel")}
            row[variant]["us"] = run["optimized_us"]
            row["reference_us"] = run["reference_us"]  # measured in both runs; the last one is kept
        result["runs"].append(row)
    return result


def print_report(results):
    for r in results:
        print(f"\n## {r['file']}  (seconds: {r['seconds']})")
        print("| variant | * | / | + | - | pow |")
        print("|---|---|---|---|---|---|")
        for variant, ops in r["ops"].items():
            print(f"| {variant} | {ops['*']} | {ops['/']} | {ops['+']} | {ops['-']} | {ops['pow']} |")
        print("\n| flags | reference us | hessopt us | sympy.cse us | failures h/s | compile s ref/h/s |")
        print("|---|---|---|---|---|---|")
        for row in r["runs"]:
            h, s, c = row["hessopt"], row["sympy"], row["compile_seconds"]
            fastest = min(h["us"], s["us"])
            h_us, s_us = (f"**{x:.2f}**" if x == fastest else f"{x:.2f}" for x in (h["us"], s["us"]))
            print(f"| `{row['flags']}` | {row['reference_us']:.2f} | {h_us} | {s_us} | "
                  f"{h['failures']}/{s['failures']} | {c['reference']}/{c['hessopt']}/{c['sympy']} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--flags", action="append", help="compiler flags (repeatable)")
    parser.add_argument("--points", type=int, default=1024)
    parser.add_argument("--workdir", default=str(REPO_ROOT / "benchmarks" / "build"))
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    args.flags = args.flags or DEFAULT_FLAGS

    results = []
    for path in args.files:
        print(f"... {path.name}", file=sys.stderr)
        results.append(compare_file(path.resolve(), args))
    print_report(results)
    if args.json:
        args.json.write_text(json.dumps(results, indent=2))
    if any(row[v]["failures"] for r in results for row in r["runs"] for v in ("hessopt", "sympy")):
        sys.exit("correctness check FAILED")


if __name__ == "__main__":
    main()
