#!/usr/bin/env python3
"""Private cones of the outputs, and an upper bound on the operations that replacing cones could save.

usage: structure.py [--resubstitution] FILE.cpp ...

The bound assumes that any cone can be replaced by --replacement-cost operations and picks the best disjoint
cones. It looks at the shape of the graph only, not at whether such a replacement exists."""
import argparse

from common import dominator_tree, is_output, load, node_cost


def saving_bound(graph, order, children, cone, replacement_cost):
    best = {}
    for node in order:
        inner = sum(best[child] for child in children[node])
        best[node] = max(inner, cone[node] - replacement_cost) if node_cost(graph, node) else inner
    return sum(best[child] for child in children[None])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+")
    parser.add_argument("--resubstitution", action="store_true", help="set CppParser.resubstitution")
    parser.add_argument("--replacement-cost", type=int, default=3)
    args = parser.parse_args()
    for path in args.files:
        graph = load(path, args.resubstitution)
        order, children, cone = dominator_tree(graph)
        total = sum(node_cost(graph, node) for node in graph)
        outputs = [cone[node] for node in children[None] if is_output(graph, node)]
        bound = saving_bound(graph, order, children, cone, args.replacement_cost)
        print(f"{path}: {total} operations; output cones: mean {sum(outputs) / len(outputs):.1f}, "
              f"{100 * sum(outputs) / total:.0f}% of the operations; bound {100 * bound / total:.0f}%", flush=True)


if __name__ == "__main__":
    main()
