"""CppParser.resubstitution: nodes redefined as one operation on two existing nodes."""

import networkx as nx
import pytest

pytest.importorskip("numpy")

from helpers import CASES, DATA_DIR, GXX, compile_and_compare, parse  # noqa: E402
from hessopt.cpp_parser import CppParser  # noqa: E402
from hessopt.graph_parser import GraphParser  # noqa: E402
from hessopt.resubstitution import Resubstitution, private_cone, total_cost  # noqa: E402


def make_graph(definitions, outputs):
    """{node: (operator, inputs)}; names used but not defined become inputs."""
    graph = nx.DiGraph()
    for node, (operator, inputs) in definitions.items():
        for name in inputs:
            if name not in graph:
                graph.add_node(name, kind="input", variable=name, level=0)
        graph.add_node(node, kind="output" if node in outputs else "middle", operator=operator, fix="infix",
                       symmetric=operator in "+*", variable=node, level=1)
        for order, name in enumerate(inputs):
            if graph.has_edge(name, node):
                graph[name][node]["fold"] += 1
            else:
                graph.add_edge(name, node, fold=1, order=order)
    return graph


def test_sum_becomes_a_product_and_its_dead_inputs_disappear():
    graph = make_graph({
        "s": ("+", "ab"), "t": ("*", "sd"),                      # a + b, used by another output
        "ac": ("*", "ac"), "bc": ("*", "bc"), "n": ("+", ["ac", "bc"]),  # a*c + b*c = s * c
    }, outputs=("t", "n"))
    search = Resubstitution(graph)
    assert total_cost(graph) == 5
    assert search.run_pass() == 2
    assert total_cost(graph) == 3
    assert "ac" not in graph and "bc" not in graph
    assert graph.nodes["n"]["operator"] == "*" and set(graph.predecessors("n")) == {"s", "c"}


def test_inputs_used_elsewhere_are_not_counted_as_savings():
    graph = make_graph({
        "s": ("+", "ab"), "t": ("*", "sd"),
        "ac": ("*", "ac"), "bc": ("*", "bc"), "n": ("+", ["ac", "bc"]),
        "u": ("-", ["ac", "d"]), "v": ("-", ["bc", "d"]),        # both products stay alive
    }, outputs=("t", "n", "u", "v"))
    assert private_cone(graph, "n")[0] == 1
    assert Resubstitution(graph).run_pass() == 0


def test_a_node_is_never_defined_by_its_own_descendants():
    # n = a*b + c*b; its descendant m = n - d gives n = m + d, which would be a cycle
    graph = make_graph({"ab": ("*", "ab"), "cb": ("*", "cb"), "n": ("+", ["ab", "cb"]), "m": ("-", "nd"),
                        "o": ("*", "me")}, outputs=("o",))
    Resubstitution(graph).run_pass()
    assert nx.is_directed_acyclic_graph(graph)
    assert "n" in graph.predecessors("m")


@pytest.mark.skipif(GXX is None, reason="g++ not available")
@pytest.mark.parametrize("reciprocal_keys", [False, True])
@pytest.mark.parametrize("name", CASES)
def test_generated_code_matches_original(name, reciprocal_keys, tmp_path, monkeypatch):
    monkeypatch.setattr(GraphParser, "reciprocal_keys", reciprocal_keys)
    plain = parse(name).function.graph
    monkeypatch.setattr(CppParser, "resubstitution", True)
    function = parse(name).function
    graph = function.graph
    assert total_cost(graph) <= total_cost(plain)
    assert nx.is_directed_acyclic_graph(graph)
    assert not [n for n in graph if graph.nodes[n]["kind"] == "middle" and not graph.out_degree(n)]
    assert all(n in graph for n in function.key_to_unique_operator_nodes.values())
    result = compile_and_compare(DATA_DIR / f"{name}.ey.cpp", function, tmp_path)
    assert result["compared"] > 0
    assert result["failures"] == 0, result
