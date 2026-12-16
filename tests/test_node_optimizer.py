"""Polynomial factoring candidates W = R + V*U must be algebraically exact."""

import pytest

from hessopt.canonical import CanonicalForm, addForms, multiplyForms
from hessopt.node_optimizer import NodeOptimizer

A, B, C, D = 2, 3, 5, 7  # atom primes


def form(subforms):
    result = CanonicalForm()
    result.subforms = dict(subforms)
    return result


POLYNOMIALS = {
    "(a+b)^2": {A * A: 1, A * B: 2, B * B: 1},
    "ac+ad+bc+bd": {A * C: 1, A * D: 1, B * C: 1, B * D: 1},
    "ab+ac+d": {A * B: 1, A * C: 1, D: 1},
}


@pytest.fixture
def log_file(tmp_path):
    return str(tmp_path / "node_optimizer.log")


@pytest.mark.parametrize("name", POLYNOMIALS)
def test_every_candidate_reconstructs_the_polynomial(name, log_file):
    original = form(POLYNOMIALS[name])
    optimizer = NodeOptimizer(original, log_file, {})
    optimizer.findPotentialSolutions()
    assert optimizer.potentialSolutions, "expected at least one factoring candidate"

    for candidate in optimizer.potentialSolutions:
        quotient, divider, divisible, remainder = candidate.getForms()
        assert multiplyForms(divider, quotient).subforms == divisible.subforms
        assert addForms(divisible, remainder).subforms == original.subforms


@pytest.mark.parametrize("name", POLYNOMIALS)
def test_optimize_result_is_exact(name, log_file):
    original = form(POLYNOMIALS[name])
    result = NodeOptimizer(original, log_file, {}).optimize()
    assert result.dividingWasPossible
    product = multiplyForms(result.deviderForm, result.quotientForm)
    assert product.subforms == result.divisibleForm.subforms
    assert addForms(result.divisibleForm, result.remainderForm).subforms == original.subforms


def test_relatively_prime_terms_cannot_be_divided(log_file):
    result = NodeOptimizer(form({A: 1, B: 1, C: 1}), log_file, {}).optimize()
    assert not result.dividingWasPossible
    terms = sorted(tuple(f.subforms.items()) for f in result.relativelyPrimes)
    assert terms == [((A, 1),), ((B, 1),), ((C, 1),)]
