"""Statement order of the generated function (GraphParser.emit_order)."""

import networkx as nx
import pytest

from helpers import generate_function, parse


@pytest.mark.parametrize("name", ["d2_ee_ppps_AA", "d_ne_pp_A0", "synthetic_expressions"])
def test_dfs_order_is_a_topological_order_of_all_nodes(name):
    function = parse(name).function
    function.emit_order = "dfs"
    order = function.emission_order()
    assert sorted(order) == sorted(function.graph.nodes)
    position = {node: index for index, node in enumerate(order)}
    assert all(position[u] < position[v] for u, v in function.graph.edges)


def test_dfs_order_emits_outputs_earlier():
    # Topological order puts most outputs at the very end; DFS spreads them through the function.
    def first_output_line(order):
        function = parse("d2_ee_ppps_AA").function
        function.emit_order = order
        lines = generate_function(function, "f").splitlines()
        return next(i for i, line in enumerate(lines) if "+=" in line) / len(lines)

    assert first_output_line("dfs") < first_output_line("topological")


def test_default_order_is_networkx_topological_sort():
    function = parse("d_kinetic1").function
    assert function.emission_order() == list(nx.topological_sort(function.graph))


def test_unknown_order_is_rejected():
    function = parse("d_kinetic1").function
    function.emit_order = "random"
    with pytest.raises(ValueError):
        function.emission_order()
