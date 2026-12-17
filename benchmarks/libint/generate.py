#!/usr/bin/env python3
"""Generate all C++ variants for the (pp|ps) Hessian benchmark against libint.

Writes into OUT/src:
  orig/     the 7 generated automateusz functions the 10 Hessian blocks need (from testData)
  derived/  the 7 hand-written permutation blocks (AD BB BC BD CC CD DD) from automateusz_gto_d2
  hessopt/  hessopt-optimized versions of orig/ (same function names)
  merged/   merged_orig.cpp: the 6 independent blocks (AA AB AC BB BC CC) as ONE function;
            merged_hessopt.cpp: that function optimized by hessopt as one graph

usage: generate.py --automateusz PATH_TO_automateusz_gto_d2 [--out DIR] [--max-expanded-power N]
"""
import argparse
import contextlib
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

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402

INPUTS = REPO_ROOT / "testData" / "automateusz_cpp_backup_low_level_optimized_ey"
GENERATED = ["ppps_AA", "ppps_AB", "ppps_AC", "ppsp_AC", "pspp_AA", "pspp_AB", "sppp_AA"]
DERIVED = ["AD", "BB", "BC", "BD", "CC", "CD", "DD"]
HEADER = "#include <cmath>\nnamespace {\n    const double Pi = M_PI;\n}\n"


def optimize(src, frozen, name=None):
    parser = CppParser(str(src), variables_to_freeze=frozen)
    buffer = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
        parser.function.write_function_from_graph(name or parser.function.name, buffer)
    return parser.function.name, buffer.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--automateusz", required=True, type=Path, help="clone of chemiczny/automateusz_gto_d2")
    ap.add_argument("--out", type=Path, default=REPO_ROOT / "benchmarks" / "build" / "libint")
    ap.add_argument("--max-expanded-power", type=int, help="override GraphParser.max_expanded_power")
    args = ap.parse_args()
    if args.max_expanded_power is not None:
        GraphParser.max_expanded_power = args.max_expanded_power

    src = args.out / "src"
    for sub in ("orig", "derived", "hessopt", "merged"):
        (src / sub).mkdir(parents=True, exist_ok=True)
    for name in GENERATED:
        shutil.copy(INPUTS / f"d2_ee_{name}.ey.cpp", src / "orig")
    for block in DERIVED:
        shutil.copy(args.automateusz / "src" / f"d2_ee_ppps_{block}.cpp", src / "derived")

    frozen = set(benchmark.DEFAULT_FROZEN)
    for name in GENERATED:
        path = src / "orig" / f"d2_ee_{name}.ey.cpp"
        start = time.perf_counter()
        function_name, code = optimize(path, frozen)
        text = path.read_text()
        (src / "hessopt" / path.name).write_text(text[:text.index("void " + function_name)] + code)
        print(f"hessopt {path.name}: {time.perf_counter() - start:.1f} s")

    subprocess.run([sys.executable, str(HERE / "build_merged.py"), str(src / "orig"),
                    str(src / "merged" / "merged_orig.cpp")], check=True)
    start = time.perf_counter()
    _, code = optimize(src / "merged" / "merged_orig.cpp", {f"{v}_ABCD" for v in benchmark.DEFAULT_FROZEN},
                       "merged_ppps_hessian")
    (src / "merged" / "merged_hessopt.cpp").write_text(HEADER + code)
    print(f"hessopt merged: {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main()
