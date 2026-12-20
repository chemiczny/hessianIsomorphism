"""End-to-end numerical check: original vs regenerated function, compiled with g++.

Unlike the golden tests, these stay valid when the optimizer legitimately changes the
generated code: they only require that every output matches the original function.
"""

import pytest

from helpers import CASES, DATA_DIR, GXX, compile_and_compare, parse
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
