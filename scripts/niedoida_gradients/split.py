"""Write optimized kernels (optimize.py) as C++, split into functions of a limited size.

usage: split.py GRAPHS_DIR OUT_DIR MAX_OPERATIONS [KERNEL ...]

A kernel with more than MAX_OPERATIONS becomes a driver that calls <kernel>_1, <kernel>_2, ... Each part is a
consecutive piece of the DFS statement order. The values that later parts need go through one array t[], whose slots
are reused after the last use. The cuts minimize the number of values stored and loaded. Every function is written to
its own file OUT_DIR/<function>.cpp (g++ would inline a static function called once, and undo the split)."""
import contextlib
import copy
import io
import pickle
import re
import sys
from collections import defaultdict, deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]

INPUTS = [f"{v}{c}" if v != "e" else f"{c.lower()}e" for c in "ABCD" for v in ("e", "x", "y", "z")]
NAME = re.compile(r"\b[A-Za-z_]\w*\b(?!\s*\[)")
LICENSE = """/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

"""


def statement_list(function):
    """[(target, expression, names used, operations)]; target is a variable, or an output such as gx[3]"""
    function = copy.deepcopy(function)
    function.emit_order = "dfs"
    buffer = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()):
        function.write_function_from_graph("f", buffer)
    text = buffer.getvalue()
    text = text[text.index("{") + 1:text.rindex("}")]
    result, defined = [], set()
    for line in text.split(";"):
        if not line.strip():
            continue
        m = re.fullmatch(r"\s*(?:(?:const )?double (\w+) =|(g[xyz]\[\d+\]) \+=)(.*)", line, re.S)
        assert m, line
        expression = " ".join(m[3].split())
        used = {n for n in NAME.findall(expression) if n in defined}
        result.append((m[1] or m[2], expression, used, len(re.findall(r"[-+*/]|std::", expression))))
        if m[1]:
            assert m[1] not in defined
            defined.add(m[1])
    return result


def cut(statements, limit):
    """Ends of the parts: at most `limit` operations each, fewest values passed between parts."""
    n = len(statements)
    position = {s[0]: i for i, s in enumerate(statements)}
    last = dict(position)
    for i, s in enumerate(statements):
        for u in s[2]:
            last[u] = i
    change = [0] * (n + 1)  # live[i]: values defined before statement i and used at i or later
    for v, i in position.items():
        change[i + 1] += 1
        change[last[v] + 1] -= 1
    live, total = [], 0
    for c in change:
        total += c
        live.append(total)
    operations = [0]
    for s in statements:
        operations.append(operations[-1] + s[3])
    parts = -(-operations[-1] // limit)
    while True:  # the fewest parts for which the cuts can be placed
        best = [{0: (0, None)}]
        for _ in range(parts):
            step, window = {}, deque()  # window: possible starts i, cheapest first
            for j in range(1, n + 1):
                i = j - 1
                if i in best[-1]:
                    while window and best[-1][window[-1]][0] > best[-1][i][0]:
                        window.pop()
                    window.append(i)
                while window and operations[j] - operations[window[0]] > limit:
                    window.popleft()
                if window:
                    step[j] = (best[-1][window[0]][0] + live[j], window[0])
            best.append(step)
        if n in best[-1]:
            break
        parts += 1
    ends, j = [], n
    for k in range(parts, 0, -1):
        ends.append(j)
        j = best[k][j][1]
    return ends[::-1]


def signature(name, extra=(), indent=""):
    parameters = [f"const double {p}" for p in INPUTS] + ["const double* const bs"]
    parameters += ["double* const t"] * bool(extra) + [f"double* const g{x}" for x in "xyz"]
    return f"{indent}void {name}(" + ", ".join(parameters) + ")"


def code(name, body, split):
    text = "\n".join(body)
    pi = "\nnamespace {\n    static const double Pi = M_PI;\n}\n" if re.search(r"\bPi\b", text) else ""
    return (LICENSE + '#include "gto_d1_kit/gto_d1.hpp"\n#include <cmath>\n' + pi + "\n"
            + signature(name, split) + "\n{\n" + text + "\n}\n")


def write(name, function, limit):
    """{function name: code}, number of values in t[]"""
    statements = statement_list(function)

    def line(s):
        return f"    {s[0]} += {s[1]};" if "[" in s[0] else f"    const double {s[0]} = {s[1]};"

    if sum(s[3] for s in statements) <= limit:
        return {name: code(name, [line(s) for s in statements], ())}, 0
    ends = cut(statements, limit)
    part_of, users = {}, defaultdict(set)
    start = 0
    for k, end in enumerate(ends):
        for s in statements[start:end]:
            part_of[s[0]] = k
            for u in s[2]:
                users[u].add(k)
        start = end
    slot, free, size, start, files = {}, [], 0, 0, {}
    for k, end in enumerate(ends):
        body, loaded = [], set()
        for s in statements[start:end]:
            for u in sorted(s[2]):
                if part_of[u] < k and u not in loaded:
                    loaded.add(u)
                    body.append(f"    const double {u} = t[{slot[u]}];")
            body.append(line(s))
        # slots read for the last time here may be overwritten by this part's stores, which come after all loads
        free = sorted(free + [slot[u] for u in slot if max(users[u]) == k], reverse=True)
        slot = {u: i for u, i in slot.items() if max(users[u]) > k}
        for s in statements[start:end]:
            if users[s[0]] and max(users[s[0]]) > k:
                if not free:
                    free, size = [size], size + 1
                slot[s[0]] = free.pop()
                body.append(f"    t[{slot[s[0]]}] = {s[0]};")
        files[f"{name}_{k + 1}"] = code(f"{name}_{k + 1}", body, ("t",))
        start = end
    arguments = ", ".join(INPUTS + ["bs", "t", "gx", "gy", "gz"])
    files[name] = code(name, [f"    double t[{size}];"] + [
        f"    {name}_{k + 1}({arguments});" for k in range(len(ends))], ())
    return files, size


if __name__ == "__main__":
    graphs, out, limit = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    sys.setrecursionlimit(10 ** 6)
    for path in [graphs / f"{k}.pickle" for k in sys.argv[4:]] or sorted(graphs.glob("*.pickle")):
        with open(path, "rb") as f:
            function = pickle.load(f)
        files, size = write(path.stem, function, limit)
        for name, text in files.items():
            (out / f"{name}.cpp").write_text(text)
        print(path.stem, f"{max(1, len(files) - 1)} parts, t[{size}]", flush=True)
