#!/usr/bin/env python3
"""Generate all C++ variants for the ERI gradient benchmark of one primitive quartet against libint.

niedoida computes the gradient with respect to each of the 4 centers with one generated function
(eri_gradient_<ls>_<k>), called with the centers in some order, and scatters its elements to the ABCD
order (gto_d1_kit/src/d_ee_<shells>_{A,B,C,D}*.ey.cpp). QUARTETS below lists these calls.

Writes into OUT:
  quartet.hpp   sizes, declarations, the calls with their element permutations (included by bench.cpp)
  src/split/        niedoida as built: stage functions (_ints, _vr, _et, _hr) and driver, one file each,
                    plus a minimal gto_d1_kit/gto_d1.hpp declaring them
  src/glued/        the same functions glued into one function each (testData/d1_ee)
  src/hessopt/      hessopt-optimized glued/ (same function names)
  src/hessopt_dfs/  the same, statements emitted in DFS order
  src/merged/       merged_glued.cpp: the calls for the 3 centers that are not taken from translational
                    invariance, inlined into ONE function; merged_hessopt(_dfs).cpp: that, optimized as one graph

usage: generate.py --quartet ppps|pppp --niedoida-src NIEDOIDA/gto_d1_kit/src [--out DIR]
"""
import argparse
import contextlib
import copy
import io
import itertools
import math
import random
import re
import shutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402

GLUED = REPO_ROOT / "testData" / "d1_ee"
HEADER = "#include <cmath>\nnamespace {\n    const double Pi = M_PI;\n}\n"
CENTERS = "ABCD"
PARAMS = ["ae", "xA", "yA", "zA", "be", "xB", "yB", "zB", "ce", "xC", "yC", "zC", "de", "xD", "yD", "zD"]
CENTER_PARAMS = {c: PARAMS[4 * i:4 * i + 4] for i, c in enumerate(CENTERS)}
EMIT_ORDERS = ("topological", "dfs")

# shells: angular momentum per center; files: generated family letter -> function; calls: per center
# (A, B, C, D) the family and the center order it is called with (from niedoida's dispatchers);
# invariance: the center that the "three"/"merged" variants take from translational invariance.
QUARTETS = {
    "ppps": dict(shells="ppps", function="eri_gradient_1110", files={"A": "_1", "C": "_3", "D": "_4"},
                 calls=[("A", "ABCD"), ("A", "BACD"), ("C", "ABCD"), ("D", "ABCD")], invariance="B"),
    "pppp": dict(shells="pppp", function="eri_gradient_1111", files={"A": "_1"},
                 calls=[("A", "ABCD"), ("A", "BACD"), ("A", "CDAB"), ("A", "DCAB")], invariance="D"),
}
L = {"s": 0, "p": 1}


def optimize(src, frozen, name=None):
    """Parse once, return the function name and {emit_order: code}."""
    parser = CppParser(str(src), variables_to_freeze=frozen)
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
    codes = {}
    for order in EMIT_ORDERS:
        function = copy.deepcopy(parser.function)  # writing renames and inlines nodes in place
        function.emit_order = order
        buffer = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()):
            function.write_function_from_graph(name or function.name, buffer)
        codes[order] = buffer.getvalue()
    return parser.function.name, codes


def body_statements(path, name):
    body = benchmark.extract_function(path.read_text(), name, "x")
    body = body[body.index("{") + 1:body.rindex("}")]
    body = re.sub(r"//[^\n]*", "", body)
    return [" ".join(s.split()) for s in body.split(";") if s.strip()]


def element_permutation(shells, order):
    """perm[e] = ABCD element index of element e of a function called with the centers in `order`."""
    dims = [3 if s == "p" else 1 for s in shells]          # dims of A, B, C, D
    pos = {c: i for i, c in enumerate(order)}              # center -> argument position
    fdims = [dims[CENTERS.index(c)] for c in order]
    perm = []
    for idx in itertools.product(*[range(d) for d in fdims]):  # function element order (row-major)
        abcd = [idx[pos[c]] for c in CENTERS]
        e = 0
        for c, n in zip(CENTERS, abcd):
            e = e * dims[CENTERS.index(c)] + n
        perm.append(e)
    return perm


def frozen_definitions(statements):
    return [(m[1], m[2]) for s in statements
            if (m := re.match(r"(?:const\s+)?double\s+(\w+)\s*=\s*(.+)$", s)) and m[1] in benchmark.DEFAULT_FROZEN]


def evaluate(expr, env):
    return eval(re.sub(r"std::", "math.", expr), {"math": math}, env)


def write_merged(cfg, out):
    """Inline the calls of the 3 centers that are not taken from invariance into one function.

    Every copy's frozen variables (p, q, xP, xAB, ...) are matched numerically against those of the ABCD
    order: equal -> the ABCD name (a shared atom), opposite sign -> an ordinary local -(name) that hessopt
    canonicalizes. Other locals get a per-copy suffix."""
    rng = random.Random(1)
    point = {p: rng.uniform(0.5, 2.0) for p in PARAMS}
    abcd_values, lines = {}, []
    centers = [c for c in CENTERS if c != cfg["invariance"]]
    for center in centers:
        family, order = cfg["calls"][CENTERS.index(center)]
        name = cfg["function"] + cfg["files"][family]
        statements = body_statements(GLUED / f"d_ee_{cfg['shells']}_{family}4.ey.cpp", name)
        actual = [v for c in order for v in CENTER_PARAMS[c]]
        mapping = dict(zip(PARAMS, actual))
        locals_ = {m for s in statements for m in re.findall(r"double\s+(\w+)\s*=", s)}
        mapping.update({v: f"{v}_{center}" for v in locals_})
        mapping.update({f"g{k}": f"g{k}{center}" for k in "xyz"})
        rename = lambda s: re.sub(r"\b\w+\b", lambda m: mapping.get(m[0], m[0]), s)  # noqa: E731
        env = dict(point)
        frozen = dict(frozen_definitions(statements))
        for statement in statements:
            target = re.match(r"(?:const\s+)?double\s+(\w+)\s*=\s*(.+)$", statement)
            if target and target[1] in frozen:
                var, expr = target[1], rename(target[2])
                value = evaluate(expr, env)
                if order == "ABCD":
                    mapping[var] = var
                    env[var] = value
                    if var in abcd_values:  # already defined by an earlier ABCD copy
                        assert math.isclose(abcd_values[var], value), var
                        continue
                    abcd_values[var] = value
                    lines.append(f"    const double {var} = {expr};")
                    continue
                match = [(n, s) for n, v in abcd_values.items() for s in (1, -1) if math.isclose(s * v, value)]
                assert match, f"no ABCD frozen variable equals {var} of order {order}"
                n, sign = match[0]
                if sign == 1:
                    mapping[var] = n
                else:
                    lines.append(f"    const double {var}_{center} = -{n};")
                env[mapping[var]] = value
                continue
            lines.append("    " + rename(statement) + ";")
    args = [f"    const double {p}" for p in PARAMS] + ["    const double* const bs"]
    args += [f"    double* const g{k}{c}" for c in centers for k in "xyz"]
    out.write_text(HEADER + f"void merged_{cfg['shells']}_gradient(\n" + ",\n".join(args) + ")\n{\n"
                   + "\n".join(lines) + "\n}\n")
    return centers


def write_split(cfg, niedoida_src, out_dir):
    """Copy niedoida's stage files and write a header declaring every function they define."""
    declarations = []
    for family in cfg["files"]:
        for stage in range(5):
            src = niedoida_src / f"d_ee_{cfg['shells']}_{family}{stage}.ey.cpp"
            text = src.read_text()
            shutil.copy(src, out_dir / src.name)
            signature = re.search(r"void \w+\([^)]*\)", text)[0]
            declarations.append(" ".join(signature.split()) + ";")
    (out_dir / "include" / "gto_d1_kit").mkdir(parents=True, exist_ok=True)
    (out_dir / "include" / "gto_d1_kit" / "gto_d1.hpp").write_text(
        "#pragma once\n#include <cstddef>\n" + "\n".join(declarations) + "\n")


def write_quartet_header(cfg, merged_centers, out):
    shells = cfg["shells"]
    nelem = math.prod(3 if s == "p" else 1 for s in shells)
    mmax = sum(L[s] for s in shells) + 1
    text = open(GLUED / f"d_ee_{shells}_A4.ey.cpp").read()
    assert f"bs[{mmax}]" in text and f"bs[{mmax + 1}]" not in text, "unexpected number of Boys values"
    lines = ["#pragma once", f"constexpr int NELEM = {nelem};", f"constexpr int MMAX = {mmax};",
             "constexpr int SHELL_L[4] = {" + ", ".join(str(L[s]) for s in shells) + "};",
             f"constexpr int INVARIANCE_CENTER = {CENTERS.index(cfg['invariance'])};",
             "#define GRADIENT_ARGS \\", "    " + ", ".join(["const double"] * 16)
             + ", const double* const, double* const, double* const, double* const"]
    for family, suffix in cfg["files"].items():
        lines.append(f"void {cfg['function']}{suffix}(GRADIENT_ARGS);")
    lines.append("using GradientFn = void (*)(GRADIENT_ARGS);")
    lines.append("struct Call { GradientFn fn; int order[4]; bool identity; int perm[NELEM]; };")
    lines.append("static const Call CALLS[4] = {")
    for family, order in cfg["calls"]:
        perm = element_permutation(shells, order)
        lines.append(f"    {{{cfg['function']}{cfg['files'][family]}, {{"
                     + ", ".join(str(CENTERS.index(c)) for c in order) + "}, "
                     + ("true" if perm == list(range(nelem)) else "false") + ", {"
                     + ", ".join(map(str, perm)) + "}},")
    lines.append("};")
    lines.append("constexpr int MERGED_CENTERS[3] = {" + ", ".join(str(CENTERS.index(c)) for c in merged_centers)
                 + "};")
    lines.append(f"__attribute__((weak)) void merged_{shells}_gradient(" + ", ".join(["const double"] * 16)
                 + ", const double* const" + ", double* const" * 9 + ");")
    lines.append(f"static auto* const MERGED_FN = merged_{shells}_gradient;")
    out.write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quartet", choices=sorted(QUARTETS), required=True)
    ap.add_argument("--niedoida-src", required=True, type=Path, help="niedoida's gto_d1_kit/src directory")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    cfg = QUARTETS[args.quartet]
    out = args.out or REPO_ROOT / "benchmarks" / "build" / "libint_gradient" / args.quartet

    src = out / "src"
    for sub in ("split", "glued", "hessopt", "hessopt_dfs", "merged"):
        (src / sub).mkdir(parents=True, exist_ok=True)
    write_split(cfg, args.niedoida_src, src / "split")

    frozen = set(benchmark.DEFAULT_FROZEN)
    for family in cfg["files"]:
        path = src / "glued" / f"d_ee_{cfg['shells']}_{family}4.ey.cpp"
        shutil.copy(GLUED / path.name, path)
        start = time.perf_counter()
        function_name, codes = optimize(path, frozen)
        text = path.read_text()
        header = text[:text.index("void " + function_name)]
        (src / "hessopt" / path.name).write_text(header + codes["topological"])
        (src / "hessopt_dfs" / path.name).write_text(header + codes["dfs"])
        print(f"hessopt {path.name}: {time.perf_counter() - start:.1f} s")

    merged = src / "merged" / "merged_glued.cpp"
    merged_centers = write_merged(cfg, merged)
    start = time.perf_counter()
    _, codes = optimize(merged, frozen, f"merged_{cfg['shells']}_gradient")
    (src / "merged" / "merged_hessopt.cpp").write_text(HEADER + codes["topological"])
    (src / "merged" / "merged_hessopt_dfs.cpp").write_text(HEADER + codes["dfs"])
    print(f"hessopt merged: {time.perf_counter() - start:.1f} s")
    write_quartet_header(cfg, merged_centers, out / "quartet.hpp")


if __name__ == "__main__":
    main()
