"""Unit tests for canonical polynomial forms (monomial = product of atom primes)."""

import pytest

from hessopt.canonical import (CanonicalForm, CanonicalSubformFactory, add_forms, multiply_forms,
                               reverse_form_sign, subtract_forms)

A, B, C = 2, 3, 5  # atom primes


def form(subforms):
    result = CanonicalForm()
    result.subforms = dict(subforms)
    return result


def test_add_merges_coefficients_and_drops_zeros():
    result = add_forms(form({A: 1, B: 2}), form({B: -2, C: 1}))
    assert result.subforms == {A: 1, C: 1}


def test_subtract():
    assert subtract_forms(form({A: 1}), form({A: 1, B: 3})).subforms == {B: -3}


def test_subtract_self_is_empty():
    f = form({A: 2, A * B: 1})
    assert subtract_forms(f, f).subforms == {}


def test_multiply_is_polynomial_product():
    # (a + b)^2 = a^2 + 2ab + b^2
    a_plus_b = form({A: 1, B: 1})
    assert multiply_forms(a_plus_b, a_plus_b).subforms == {A * A: 1, A * B: 2, B * B: 1}


def test_multiply_by_integer_constant():
    # integer constants are stored under monomial key 1
    assert multiply_forms(form({1: 3}), form({A: 2, B: 1})).subforms == {A: 6, B: 3}


def test_reverse_sign():
    assert reverse_form_sign(form({A: 1, B: -2})).subforms == {A: -1, B: 2}


def test_operations_do_not_mutate_inputs():
    left, right = form({A: 1}), form({A: 1, B: 1})
    add_forms(left, right)
    subtract_forms(left, right)
    multiply_forms(left, right)
    assert left.subforms == {A: 1}
    assert right.subforms == {A: 1, B: 1}


def test_key_ignores_insertion_order():
    assert form({A: 1, B: 2, C: 3}).generate_key() == form({C: 3, A: 1, B: 2}).generate_key()


@pytest.mark.parametrize("other", [{A: 1, B: 3}, {A: 1}, {A: 1, B: 2, C: 1}, {A * B: 2}])
def test_key_distinguishes_different_forms(other):
    assert form({A: 1, B: 2}).generate_key() != form(other).generate_key()


def test_key_is_stable():
    # md5 of str(sorted(items)) on purpose: the key must not depend on PYTHONHASHSEED,
    # and pickled graphs / golden outputs rely on it not changing.
    assert form({A: 1, B: 2}).generate_key() == 0xef40858fbef81284b2cf14b3dc5e78ca


def test_subform_factory_hands_out_consecutive_primes():
    factory = CanonicalSubformFactory()
    keys = [factory.create_subform(f"n{i}") for i in range(6)]
    assert keys == [2, 3, 5, 7, 11, 13]
    assert factory.subform_id_to_node[5] == "n2"
    assert factory.node_to_subform_id["n4"] == 11


# --- fingerprint algebra ---------------------------------------------------------------------------------------------

from hessopt.canonical import (FINGERPRINT_MODULUS, ExpandedAlgebra, FingerprintAlgebra,  # noqa: E402
                               atom_fingerprint)


def test_atom_fingerprint_is_deterministic():
    # Pinned like the md5 key above: output must not depend on the run, the machine or PYTHONHASHSEED.
    assert atom_fingerprint(2) == 77944297861281675705646322890382532718
    assert atom_fingerprint(3) == 70633480803821546766962532248722481790


def test_atom_fingerprints_are_distinct_and_not_small():
    values = [atom_fingerprint(p) for p in CanonicalSubformFactory().primes[:10000]]
    assert len(set(values)) == len(values)
    assert min(values) > 1 << 64 and max(values) < FINGERPRINT_MODULUS


@pytest.mark.parametrize("algebra", [ExpandedAlgebra, FingerprintAlgebra])
def test_algebras_agree_on_polynomial_identities(algebra):
    a, b, c, two = algebra.atom(A), algebra.atom(B), algebra.atom(C), algebra.integer(2)
    add, sub, mul = algebra.add, algebra.subtract, algebra.multiply
    key = lambda f: f.generate_key()  # noqa: E731
    square = mul(add(a, b), add(a, b))
    assert key(square) == key(add(add(mul(a, a), mul(two, mul(a, b))), mul(b, b)))
    assert key(sub(add(a, b), b)) == key(a)
    assert key(algebra.negate(sub(a, b))) == key(sub(b, a))
    assert key(mul(add(a, b), c)) == key(add(mul(c, a), mul(b, c)))
    assert key(square) != key(add(mul(a, a), mul(b, b)))
    assert key(sub(a, b)) != key(sub(b, a))
    assert algebra.integer_value(algebra.integer(-7)) == -7


def test_fingerprint_is_the_polynomial_value_mod_p():
    a, b = FingerprintAlgebra.atom(A), FingerprintAlgebra.atom(B)
    x, y = atom_fingerprint(A), atom_fingerprint(B)
    algebra = FingerprintAlgebra
    form = algebra.subtract(algebra.multiply(a, a), algebra.multiply(b, algebra.integer(3)))
    assert form.generate_key() == (x * x - 3 * y) % FINGERPRINT_MODULUS
