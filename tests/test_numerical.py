"""End-to-end numerical check: original vs regenerated function, compiled with g++.

Unlike the golden tests, these stay valid when the optimizer legitimately changes the
generated code: they only require that every output matches the original function.
"""

import pytest

from helpers import CASES, DATA_DIR, GXX, compile_and_compare, parse
from hessopt.cpp_parser import CppParser
from hessopt.graph_parser import GraphParser

pytestmark = pytest.mark.skipif(GXX is None, reason="g++ not available")


@pytest.mark.parametrize("name", CASES)
def test_regenerated_function_matches_original(name, tmp_path):
    parser = parse(name)
    result = compile_and_compare(DATA_DIR / f"{name}.ey.cpp", parser.function, tmp_path)
    assert result["compared"] > 0
    assert result["failures"] == 0, result


@pytest.mark.parametrize("name", ["d2_ee_psss_AA", "d_kinetic1"])
def test_without_frozen_variables(name, tmp_path):
    parser = parse(name, freeze=())
    result = compile_and_compare(DATA_DIR / f"{name}.ey.cpp", parser.function, tmp_path)
    assert result["failures"] == 0, result


@pytest.mark.parametrize("name", CASES)
def test_dfs_emit_order_matches_original(name, tmp_path):
    parser = parse(name)
    parser.function.emit_order = "dfs"
    result = compile_and_compare(DATA_DIR / f"{name}.ey.cpp", parser.function, tmp_path)
    assert result["compared"] > 0
    assert result["failures"] == 0, result


@pytest.mark.parametrize("name", CASES)
def test_reciprocal_keys_match_original(name, tmp_path, monkeypatch):
    monkeypatch.setattr(GraphParser, "reciprocal_keys", True)
    parser = parse(name)
    result = compile_and_compare(DATA_DIR / f"{name}.ey.cpp", parser.function, tmp_path)
    assert result["compared"] > 0
    assert result["failures"] == 0, result


INTEGER_DIVISION = """#include <cmath>
void integer_division(
    const double ae,
    const double be,
    double* const out)
{
    const double C1 = ae / 2;
    const double C2 = ( ae + be ) / ( 2 * 3 );
    const double C3 = 1 / ( 2 * ae );
    out[0] += C1;
    out[1] += C2 * C3;
    out[2] += std::exp( ( ae - be ) / 4 );
}
"""


@pytest.mark.parametrize("reciprocal_keys", [False, True])
def test_division_by_integers_is_not_truncated(reciprocal_keys, tmp_path, monkeypatch):
    """x / 2 is written as x * (1 / 2), which must not be an integer division in C++."""
    monkeypatch.setattr(GraphParser, "reciprocal_keys", reciprocal_keys)
    source = tmp_path / "integer_division.cpp"
    source.write_text(INTEGER_DIVISION)
    parser = CppParser(str(source))
    parser.parse()
    result = compile_and_compare(source, parser.function, tmp_path)
    assert result["compared"] > 0
    assert result["failures"] == 0, result


DECIMAL_LITERALS = """#include <cmath>
void decimal_literals(
    const double ae,
    const double be,
    double* const out)
{
    const double C1 = 0.5 * ae + 2.25 * be;
    const double C2 = ( 2. * ae + 9. * be ) / 4.0;
    const double C3 = 3. / 2. * be - 0.1875 * ae;
    const double C4 = std::pow(2. * ae, -1.5) + std::pow(be, 2.);
    out[0] += C1 * C2;
    out[1] += C1 / ( 2. * C2 ) + C3;
    out[2] += C4 * std::sqrt( 0.75 ) * ( 1. / 3. );
    out[3] += 0.5 * ( C2 + C1 ) * be;
    out[4] += ( 0.5 * ae ) * 2. / 3.0;
}
"""


@pytest.mark.parametrize("canonical_keys, reciprocal_keys, resubstitution", [
    ("expanded", False, False), ("fingerprint", False, False), ("fingerprint", True, False),
    ("fingerprint", True, True)])
def test_decimal_literals_are_exact_numbers(canonical_keys, reciprocal_keys, resubstitution, tmp_path, monkeypatch):
    monkeypatch.setattr(GraphParser, "canonical_keys", canonical_keys)
    monkeypatch.setattr(GraphParser, "reciprocal_keys", reciprocal_keys)
    monkeypatch.setattr(CppParser, "resubstitution", resubstitution)
    source = tmp_path / "decimal_literals.cpp"
    source.write_text(DECIMAL_LITERALS)
    parser = CppParser(str(source))
    parser.parse()
    result = compile_and_compare(source, parser.function, tmp_path)
    assert result["compared"] > 0
    assert result["failures"] == 0, result
