#!/usr/bin/env python3
"""Generate all C++ variants for the Hessian benchmark of one primitive quartet against libint.

Writes into OUT:
  quartet.hpp  sizes, block functions, and the element remaps of the merged variant (included by common.hpp)
and into OUT/src:
  orig/     the generated automateusz functions the 10 Hessian blocks need (from testData; see quartets.py)
  derived/  the 7 hand-written permutation blocks (AD BB BC BD CC CD DD) from automateusz_gto_d2
  hessopt/  hessopt-optimized versions of orig/ (same function names)
  hessopt_dfs/  the same, statements emitted in DFS order (GraphParser.emit_order = "dfs")
  merged/   merged_orig.cpp: the 6 independent blocks (AA AB AC BB BC CC) as ONE function;
            merged_hessopt.cpp: that function optimized by hessopt as one graph;
            merged_hessopt_dfs.cpp: the same graph, statements emitted in DFS order

usage: generate.py --quartet ppss|ppps|pppp|dsss --automateusz PATH_TO_automateusz_gto_d2 [--out DIR]
                   [--max-expanded-power N]
"""
import argparse
import contextlib
import copy
import io
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))
sys.path.insert(0, str(HERE))

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402
from quartets import QUARTETS, angular_momenta, element_permutation, nelem  # noqa: E402

INPUTS = REPO_ROOT / "testData" / "automateusz_cpp_backup_low_level_optimized_ey"
BLOCKS = ["11", "12", "13", "14", "22", "23", "24", "33", "34", "44"]
BLOCK_NAMES = {"11": "AA", "12": "AB", "13": "AC", "14": "AD", "22": "BB", "23": "BC", "24": "BD", "33": "CC",
               "34": "CD", "44": "DD"}
HEADER = "#include <cmath>\nnamespace {\n    const double Pi = M_PI;\n}\n"


EMIT_ORDERS = ("topological", "dfs")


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


def write_quartet_header(cfg, out):
    """Sizes, the 10 block functions, and for the merged variant the block each copy fills and the
    element remap (destination element <- source element of the raw copy)."""
    shells = cfg["shells"]
    ls = angular_momenta(shells)
    n = nelem(shells)
    prefix = "second_derivative_ee_" + "".join(map(str, ls))
    lines = ["#pragma once", f"constexpr int NELEM = {n};", f"constexpr int MMAX = {sum(ls) + 2};",
             "constexpr int SHELL_L[4] = {" + ", ".join(map(str, ls)) + "};",
             f"constexpr int MAX_L = {max(ls)};"]
    lines += [f"void {prefix}_{b}(AUTOMATEUSZ_ARGS);" for b in BLOCKS]
    lines.append("#define BLOCK_FUNCTIONS " + ", ".join(f"{prefix}_{b}" for b in BLOCKS))
    lines.append(f"#define MERGED_FUNCTION merged_{shells}_hessian")
    targets, remaps = [], []
    for block, _, order in cfg["copies"]:
        targets.append(str([BLOCK_NAMES[b] for b in BLOCKS].index(block)))
        perm = element_permutation(shells, order)
        src_of_dst = [0] * n
        for e, d in enumerate(perm):
            src_of_dst[d] = e
        remaps.append("{" + ", ".join(map(str, src_of_dst)) + "}")
    lines.append("constexpr int MERGED_TARGET[6] = {" + ", ".join(targets) + "};")
    lines.append("constexpr int MERGED_SOURCE[6][NELEM] = {" + ", ".join(remaps) + "};")
    out.write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quartet", choices=sorted(QUARTETS), default="ppps")
    ap.add_argument("--automateusz", required=True, type=Path, help="clone of chemiczny/automateusz_gto_d2")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--max-expanded-power", type=int, help="override GraphParser.max_expanded_power")
    ap.add_argument("--reciprocal-keys", action="store_true", help="set GraphParser.reciprocal_keys")
    ap.add_argument("--resubstitution", action="store_true", help="set CppParser.resubstitution")
    args = ap.parse_args()
    GraphParser.reciprocal_keys = args.reciprocal_keys
    CppParser.resubstitution = args.resubstitution
    cfg = QUARTETS[args.quartet]
    if args.out is None:
        args.out = REPO_ROOT / "benchmarks" / "build" / "libint" / args.quartet
    if args.max_expanded_power is not None:
        GraphParser.max_expanded_power = args.max_expanded_power

    src = args.out / "src"
    for sub in ("orig", "derived", "hessopt", "hessopt_dfs", "merged"):
        (src / sub).mkdir(parents=True, exist_ok=True)
    for name in cfg["generated"]:
        shutil.copy(INPUTS / f"d2_ee_{name}.ey.cpp", src / "orig")
    for block in cfg["derived"]:
        shutil.copy(args.automateusz / "src" / f"d2_ee_{cfg['shells']}_{block}.cpp", src / "derived")
    write_quartet_header(cfg, args.out / "quartet.hpp")

    frozen = set(benchmark.DEFAULT_FROZEN)
    for name in cfg["generated"]:
        path = src / "orig" / f"d2_ee_{name}.ey.cpp"
        start = time.perf_counter()
        function_name, codes = optimize(path, frozen)
        text = path.read_text()
        header = text[:text.index("void " + function_name)]
        (src / "hessopt" / path.name).write_text(header + codes["topological"])
        (src / "hessopt_dfs" / path.name).write_text(header + codes["dfs"])
        print(f"hessopt {path.name}: {time.perf_counter() - start:.1f} s")

    subprocess.run([sys.executable, str(HERE / "build_merged.py"), args.quartet, str(src / "orig"),
                    str(src / "merged" / "merged_orig.cpp")], check=True)
    start = time.perf_counter()
    _, codes = optimize(src / "merged" / "merged_orig.cpp", frozen, f"merged_{args.quartet}_hessian")
    (src / "merged" / "merged_hessopt.cpp").write_text(HEADER + codes["topological"])
    (src / "merged" / "merged_hessopt_dfs.cpp").write_text(HEADER + codes["dfs"])
    print(f"hessopt merged: {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main()
