#!/usr/bin/env python3
"""How many operations of function A compute a value (up to sign) that function B computes too?

usage: shared_values.py [--resubstitution] A.cpp B.cpp       (--resubstitution applies to A; needs mpmath)

Both graphs are evaluated with 60 digits at the same random point, matching the inputs by name."""
import argparse
import random

import mpmath as mp
import networkx as nx

from common import is_output, load, node_cost
from hessopt.resubstitution import ordered_inputs

INPUTS = [axis + center for axis in "xyz" for center in "ABCD"] + ["ae", "be", "ce", "de"]


def evaluate(graph):
    rng = random.Random(1)
    point = {name: mp.mpf(rng.randrange(10**40, 3 * 10**40)) / 10**40
             for name in INPUTS + [f"[{i}]" for i in range(20)]}
    point.update(Pi=mp.pi, bs=mp.mpf(0))  # bs itself is only a pointer; bs[i] are the operators "[i]"
    values = {}
    for node in nx.topological_sort(graph):
        data = graph.nodes[node]
        operator = data.get("operator")
        if data["kind"] in ("integer", "input"):
            name = data["variable"]
            values[node] = point[name] if name in point else mp.mpf(name)
            continue
        if operator.startswith("["):
            values[node] = point[operator]
            continue
        inputs = ordered_inputs(graph, node)
        args = [values[pred] for pred, _ in inputs]
        if operator == "+":
            values[node] = sum(x * fold for x, (_, fold) in zip(args, inputs))
        elif operator == "*":
            values[node] = mp.fprod(x**fold for x, (_, fold) in zip(args, inputs))
        elif operator == "-":
            values[node] = -args[0] if len(args) == 1 else args[0] - args[1]
        elif operator == "/":
            values[node] = args[0] / args[1]
        else:
            values[node] = {"std::pow": mp.power, "std::exp": mp.exp, "std::sqrt": mp.sqrt}[operator](*args)
    return {node: mp.nstr(abs(value), 30) for node, value in values.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("a")
    parser.add_argument("b")
    parser.add_argument("--resubstitution", action="store_true", help="set CppParser.resubstitution for A")
    args = parser.parse_args()
    mp.mp.dps = 60
    a, b = load(args.a, args.resubstitution), load(args.b)
    values_a, values_b = evaluate(a), evaluate(b)
    outputs_a, outputs_b = ({values[n] for n in graph if is_output(graph, n)}
                            for graph, values in ((a, values_a), (b, values_b)))
    print(f"distinct outputs: A {len(outputs_a)}, B {len(outputs_b)}, common {len(outputs_a & outputs_b)}")
    known = set(values_b.values())
    total = sum(node_cost(a, node) for node in a)
    shared = sum(node_cost(a, node) for node in a if values_a[node] in known)
    print(f"A: {total} operations, {shared} of them compute a value that B computes too")
    dense = [node for node in a if node_cost(a, node) and a.out_degree(node) > 1]
    gone = sum(values_a[node] not in known for node in dense)
    print(f"nodes of A with several consumers: {len(dense)}, {100 * gone / len(dense):.0f}% of them absent from B")


if __name__ == "__main__":
    main()
