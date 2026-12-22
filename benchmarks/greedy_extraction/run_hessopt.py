"""Run hessopt on a function written by greedy.py --cpp (no frozen variables, DFS order) and count operations.

usage: run_hessopt.py FUNCTION.ey.cpp
Three settings: default, reciprocal_keys, reciprocal_keys + resubstitution. Each result is compared with the input at
a random point (the C++ statements are evaluated in Python)."""
import contextlib
import io
import math
import random
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]
import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402

source = Path(sys.argv[1])


def count(path):
    text = path.read_text()
    return sum(benchmark.count_ops(text[text.index("{", text.index("void")):]).values())


def evaluate(path, values):
    env, out = dict(values), {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if m := re.match(r"(?:const )?double (\w+) = (.*);$", line):
            env[m[1]] = eval(m[2].replace("std::", "math."), {"math": math}, env)
        elif m := re.match(r"out\[(\d+)\]\s*\+=\s*(.*);$", line):
            out[int(m[1])] = out.get(int(m[1]), 0) + eval(m[2].replace("std::", "math."), {"math": math}, env)
    return out


inputs = re.findall(r"const double (\w+),", source.read_text())
rnd = random.Random(3)
values = {x: rnd.uniform(0.3, 0.9) for x in inputs}
reference = evaluate(source, values)
print(f"{source.name}: {count(source)} operations (counted in the C++, the final += included)")
SETTINGS = (("default", False, False), ("reciprocal_keys", True, False),
            ("reciprocal_keys + resubstitution", True, True))
for name, reciprocal, resubstitution in SETTINGS:
    start = time.time()
    GraphParser.reciprocal_keys, CppParser.resubstitution, GraphParser.emit_order = reciprocal, resubstitution, "dfs"
    target = source.with_name(f"{source.stem}.hessopt_{int(reciprocal)}{int(resubstitution)}.cpp")
    parser = CppParser(str(source), variables_to_freeze=set())
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
        parser.rewrite_cpp_file(str(target))
    result = evaluate(target, values)
    worst = max(abs(result[k] - v) / abs(v) for k, v in reference.items() if v)
    print(f"  hessopt, {name}: {count(target)} operations, largest relative difference {worst:.0e}, "
          f"{time.time() - start:.0f} s")
