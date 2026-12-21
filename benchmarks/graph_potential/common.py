"""Shared by the scripts of this directory: parse a C++ function, find the private cones of its graph."""
import contextlib
import io
import sys
from pathlib import Path

import networkx as nx

BENCHMARKS = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BENCHMARKS.parent), str(BENCHMARKS)]

import benchmark  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402
from hessopt.resubstitution import node_cost  # noqa: E402


def load(path, resubstitution=False):
    """Graph of the function after the standard procedure with reciprocal_keys."""
    GraphParser.reciprocal_keys = True
    CppParser.resubstitution = resubstitution
    parser = CppParser(str(path), variables_to_freeze=set(benchmark.DEFAULT_FROZEN))
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
    return parser.function.graph


def is_output(graph, node):
    return graph.nodes[node]["kind"] == "output"


def dominator_tree(graph):
    """(order, children, cone): the dominator tree towards the outputs; its root None is a virtual sink after them.

    cone[v] is the cost of v and of everything that is used only through v. Cones are nested or disjoint."""
    order = list(nx.topological_sort(graph))
    dominator, depth = {}, {None: 0}
    for node in reversed(order):
        if is_output(graph, node) or not graph.out_degree(node):
            common = None
        else:
            consumers = graph.successors(node)
            common = next(consumers)
            for other in consumers:
                while common != other:
                    if depth[common] >= depth[other]:
                        common = dominator[common]
                    else:
                        other = dominator[other]
        dominator[node], depth[node] = common, depth[common] + 1
    cone = {node: node_cost(graph, node) for node in graph}
    children = {node: [] for node in [None, *graph]}
    for node in order:
        children[dominator[node]].append(node)
        if dominator[node] is not None:
            cone[dominator[node]] += cone[node]
    return order, children, cone
