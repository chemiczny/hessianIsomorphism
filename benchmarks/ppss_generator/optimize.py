#!/usr/bin/env python3
"""Run hessopt on a merged (pp|ss) function, or count operations.

usage: optimize.py plain|recip|resub SRC.cpp OUT_PREFIX    (writes OUT_PREFIX_topological.cpp, OUT_PREFIX_dfs.cpp)
       optimize.py count FILE.cpp ...
       optimize.py gradient-base NIEDOIDA/gto_d1_kit/src OUT_DIR   (benchmarks/libint_gradient for ppss)
"""
import sys
from pathlib import Path

BENCHMARKS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BENCHMARKS.parent), str(BENCHMARKS), str(BENCHMARKS / "libint_gradient")]

import benchmark  # noqa: E402
import generate  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402

mode = sys.argv[1]
if mode == "count":
    for name in sys.argv[2:]:
        text = Path(name).read_text()
        ops = benchmark.count_ops(text[text.index("{", text.index("void")):])
        print(name, sum(ops.values()), ops)
elif mode == "gradient-base":
    generate.QUARTETS["ppss"] = dict(
        shells="ppss", function="eri_gradient_1100", files={"A": "_1", "C": "_3"},
        calls=[("A", "ABCD"), ("A", "BACD"), ("C", "ABCD"), ("C", "ABDC")], invariance="D")
    sys.argv[1:] = ["--quartet", "ppss", "--niedoida-src", sys.argv[2], "--out", sys.argv[3]]
    generate.main()
else:
    GraphParser.reciprocal_keys = mode != "plain"
    CppParser.resubstitution = mode == "resub"
    _, codes = generate.optimize(sys.argv[2], set(benchmark.DEFAULT_FROZEN))
    for order, code in codes.items():
        Path(f"{sys.argv[3]}_{order}.cpp").write_text(generate.HEADER + code)
