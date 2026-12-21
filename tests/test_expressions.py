"""Expression parsing and CSE: equal polynomials must map to the same graph node."""

import contextlib
import io

import pytest

from hessopt.canonical import FINGERPRINT_MODULUS, atom_fingerprint
from hessopt.graph_parser import GraphParser
from hessopt.variable import Variable


def make_parser(monkeypatch, canonical_keys):
    # class attribute: GraphParser.__init__ already creates forms ("Pi", "1")
    monkeypatch.setattr(GraphParser, "canonical_keys", canonical_keys)
    graph_parser = GraphParser()
    for name in "abcde":
        graph_parser.inputs[name] = Variable(name, "const double")
    graph_parser.inputs["bs"] = Variable("bs", "const double* const")
    return graph_parser


@pytest.fixture(params=["fingerprint", "expanded"])
def parser(request, monkeypatch):
    return make_parser(monkeypatch, request.param)


@pytest.fixture
def expanded_parser(monkeypatch):
    """For tests that inspect the expanded polynomial (form.subforms)."""
    return make_parser(monkeypatch, "expanded")


def insert(parser, expression):
    with contextlib.redirect_stdout(io.StringIO()):
        return parser.insert_expression_to_graph(expression)


def key(parser, expression):
    return parser.graph.nodes[insert(parser, expression)]["canonical_key"]


@pytest.mark.parametrize("left, right", [
    ("a * b", "b * a"),
    ("( a + b ) * ( a + b )", "a * a + 2 * a * b + b * b"),
    ("a - b", "- b + a"),
    ("a - ( b - c )", "a - b + c"),
    ("a - - b", "a + b"),
    ("( a + b ) * c", "c * a + b * c"),
    ("2 * a * b", "a * b + b * a"),
    ("2. * a", "a + a"),
    ("2.0 * a", "2 * a"),
    ("0.5 * a + 0.5 * a", "a"),
    ("0.25 * a + 0.75 * a", "a * 1"),
    ("2.25 * a", "0.75 * a * 3"),
    ("0.50 * a", "a * 0.5"),
    ("0.5625 * a - 0.0625 * a", "0.5 * a"),
    ("std::pow(a, 2.)", "a * a"),
])
def test_equal_polynomials_share_a_node(parser, left, right):
    assert insert(parser, left) == insert(parser, right)


@pytest.mark.parametrize("left, right", [
    ("a * b", "a + b"),
    ("a - b", "b - a"),
    ("a * a", "a * b"),
])
def test_different_polynomials_get_different_nodes(parser, left, right):
    assert key(parser, left) != key(parser, right)


def test_polynomial_form(expanded_parser):
    parser = expanded_parser
    node = insert(parser, "( a + b ) * ( a + b )")
    a, b = parser.subform_factory.node_to_subform_id["a"], parser.subform_factory.node_to_subform_id["b"]
    assert parser.graph.nodes[node]["form"].subforms == {a * a: 1, a * b: 2, b * b: 1}


def test_polynomial_fingerprint(monkeypatch):
    parser = make_parser(monkeypatch, "fingerprint")
    node = insert(parser, "( a + b ) * ( a + b )")
    a, b = (atom_fingerprint(parser.subform_factory.node_to_subform_id[x]) for x in "ab")
    assert parser.graph.nodes[node]["canonical_key"] == (a * a + 2 * a * b + b * b) % FINGERPRINT_MODULUS


@pytest.mark.parametrize("expression", [
    "std::pow(a, 3)",
    "std::pow(b, -1)",
    "std::exp( - ( std::pow(a - b, 2) * c)  / ( a + c) )",
    "std::sqrt(Pi) * bs[0] / bs[1]",
    "1 / b",
])
def test_non_polynomial_results_are_new_atoms(parser, expression):
    # pow/exp/sqrt/division results are opaque: a single monomial with coefficient 1
    node = insert(parser, expression)
    atom = parser.subform_factory.node_to_subform_id[node]
    if parser.canonical_keys == "expanded":
        assert parser.graph.nodes[node]["form"].subforms == {atom: 1}
    else:
        assert parser.graph.nodes[node]["canonical_key"] == atom_fingerprint(atom)


def test_identical_non_polynomial_expressions_are_shared(parser):
    assert insert(parser, "std::exp( a * b )") == insert(parser, "std::exp( b * a )")


def test_unary_minus_at_start(parser):
    node = insert(parser, " - a / b")
    quotient = insert(parser, "a / b")
    assert node != quotient
    if parser.canonical_keys == "expanded":
        assert list(parser.graph.nodes[node]["form"].subforms.values()) == [-1]
    else:
        negated = -parser.graph.nodes[quotient]["canonical_key"] % FINGERPRINT_MODULUS
        assert parser.graph.nodes[node]["canonical_key"] == negated


@pytest.mark.xfail(reason="known parser limitation: unary minus before a variable after * or /; "
                          "never emitted by automateusz (only '* -2' literals, which work)",
                   strict=True)
@pytest.mark.parametrize("expression", ["a / - b", "a * - b", "( a - b ) * - c"])
def test_unary_minus_after_operator(parser, expression):
    insert(parser, expression)


@pytest.mark.xfail(reason="known parser limitation: a difference whose operands are the same node "
                          "(identically zero) raises 'Zero or one value node!'; automateusz never "
                          "emits such expressions",
                   raises=Exception, strict=True)
def test_identically_zero_difference(parser):
    insert(parser, "( a + b ) * ( a + b ) - ( a * a + 2 * a * b + b * b )")


@pytest.mark.parametrize("left, right", [
    ("std::pow(a, 2)", "a * a"),
    ("std::pow(a - b, 2)", "std::pow(b - a, 2)"),
    ("std::pow(a - b, 2)", "a * a - 2 * a * b + b * b"),
    ("std::exp( std::pow(a - b, 2) * c )", "std::exp( c * std::pow(b - a, 2) )"),
])
def test_square_is_a_polynomial(parser, left, right):
    assert insert(parser, left) == insert(parser, right)


def test_power_expansion_can_be_disabled(parser):
    parser.max_expanded_power = 0
    assert insert(parser, "std::pow(a - b, 2)") != insert(parser, "std::pow(b - a, 2)")


@pytest.fixture
def reciprocal_parser(monkeypatch):
    """Fingerprint keys with GraphParser.reciprocal_keys: 1/x is keyed by the inverse of key(x) mod P."""
    monkeypatch.setattr(GraphParser, "reciprocal_keys", True)
    parser = make_parser(monkeypatch, "fingerprint")
    parser.strong_division_reduction = True  # a / b -> a * (1 / b), as in the second pass of CppParser.parse
    return parser


@pytest.mark.parametrize("left, right", [
    ("1 / ( b * b )", "( 1 / b ) * ( 1 / b )"),
    ("std::pow(b, -1)", "1 / b"),
    ("std::pow(a + b, -2)", "1 / ( ( a + b ) * ( a + b ) )"),
    ("1 / ( 2 * b )", "( 1 / b ) / 2"),
    ("a / ( b * c )", "( a / b ) / c"),
    ("1 / ( b * ( b + c ) )", "( 1 / b ) * ( 1 / ( b + c ) )"),
    ("( a * b ) / b", "a"),
])
def test_reciprocal_keys_merge_equal_rational_functions(reciprocal_parser, left, right):
    assert insert(reciprocal_parser, left) == insert(reciprocal_parser, right)


@pytest.mark.parametrize("left, right", [
    ("1 / b", "1 / c"),
    ("1 / ( b + c )", "1 / b + 1 / c"),
    ("1 / ( 2 * b )", "2 / b"),
])
def test_reciprocal_keys_keep_different_rational_functions_apart(reciprocal_parser, left, right):
    assert key(reciprocal_parser, left) != key(reciprocal_parser, right)


def test_reciprocal_key_value(reciprocal_parser):
    node = insert(reciprocal_parser, "1 / ( a + b )")
    a, b = (atom_fingerprint(reciprocal_parser.subform_factory.node_to_subform_id[x]) for x in "ab")
    expected = pow(a + b, FINGERPRINT_MODULUS - 2, FINGERPRINT_MODULUS)
    assert reciprocal_parser.graph.nodes[node]["canonical_key"] == expected
