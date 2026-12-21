"""Optimize glued kernels with hessopt and pickle the resulting functions (split.py writes the C++).

usage: optimize.py GLUED_DIR OUT_DIR WORKERS [KERNEL ...]"""
import contextlib
import io
import pickle
import sys
import time
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402
from hessopt.resubstitution import total_cost  # noqa: E402


def run(path):
    start = time.time()
    GraphParser.reciprocal_keys = CppParser.resubstitution = True
    parser = CppParser(str(path), variables_to_freeze=set(benchmark.DEFAULT_FROZEN))
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
    sys.setrecursionlimit(10 ** 6)
    with open(OUT / f"{path.stem}.pickle", "wb") as out:
        pickle.dump(parser.function, out)
    text = path.read_text()
    before = sum(benchmark.count_ops(text[text.index("{", text.index("void")):]).values())
    return f"{path.stem} {before} {total_cost(parser.function.graph)} {time.time() - start:.0f}s"


if __name__ == "__main__":
    GLUED, OUT = Path(sys.argv[1]), Path(sys.argv[2])
    OUT.mkdir(parents=True, exist_ok=True)
    files = [GLUED / f"{k}.cpp" for k in sys.argv[4:]] or sorted(GLUED.glob("*.cpp"), key=lambda p: p.stat().st_size)
    with Pool(int(sys.argv[3]), maxtasksperchild=1) as pool:
        for line in pool.imap_unordered(run, files, 1):
            print(line, flush=True)
