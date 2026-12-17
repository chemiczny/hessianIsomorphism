"""Golden tests: the regenerated C++ must be byte-identical to the stored reference.

These pin down the exact behaviour of the parser + optimizer, so refactoring can be checked
against them. If a change is *meant* to alter the generated code, check it numerically
(test_numerical.py / benchmarks) and then refresh the references with::

    .venv/bin/pytest tests/test_golden.py --update-golden

and review the diff of tests/golden/ before committing.
"""

import contextlib
import io

import pytest

from helpers import CASES, DATA_DIR, GOLDEN_DIR, generate_function, parse, regenerate
from hessopt.cpp_parser import CppParser
from hessopt.graph_parser import GraphParser

# Both ways of computing canonical keys must merge exactly the same nodes, so both must reproduce the golden
# files byte for byte. The references are written from the default algebra only.
ALGEBRAS = ["fingerprint", "expanded"]


@pytest.fixture(params=ALGEBRAS)
def canonical_keys(request, monkeypatch):
    monkeypatch.setattr(GraphParser, "canonical_keys", request.param)
    return request.param


def check_golden(actual, golden_name, update, canonical_keys):
    golden = GOLDEN_DIR / golden_name
    if update:
        if canonical_keys == "fingerprint":  # the default algebra writes the references
            golden.parent.mkdir(parents=True, exist_ok=True)
            golden.write_text(actual)
        return
    assert golden.exists(), f"missing {golden}; run pytest with --update-golden"
    # Compare as text but fail with a short message: the files are large.
    if actual != golden.read_text():
        expected_lines, actual_lines = golden.read_text().split("\n"), actual.split("\n")
        first = next((i for i, (e, a) in enumerate(zip(expected_lines, actual_lines)) if e != a),
                     min(len(expected_lines), len(actual_lines)))
        pytest.fail(f"{golden_name} differs from golden output at line {first + 1}:\n"
                    f"  expected: {expected_lines[first] if first < len(expected_lines) else '<EOF>'}\n"
                    f"  actual:   {actual_lines[first] if first < len(actual_lines) else '<EOF>'}\n"
                    f"({len(expected_lines)} vs {len(actual_lines)} lines)")


@pytest.mark.parametrize("name", CASES)
def test_regenerated_cpp_matches_golden(name, tmp_path, update_golden, canonical_keys):
    actual = regenerate(parse(name), tmp_path / f"{name}.cpp")
    check_golden(actual, f"{name}.cpp", update_golden, canonical_keys)


def test_merged_graph_matches_golden(update_golden, canonical_keys):
    """Mirror of scripts/merge_graph_prototype.py: merge psss_AC into ppss_AC's graph and re-canonicalize."""

    def load(name, label):
        parser = CppParser(str(DATA_DIR / f"{name}.ey.cpp"))
        with contextlib.redirect_stdout(io.StringIO()):
            parser.parse()
        parser.function.name = label
        parser.function.mark_nodes_origin()
        return parser

    first, second = load("d2_ee_psss_AC", "A"), load("d2_ee_ppss_AC", "B")
    with contextlib.redirect_stdout(io.StringIO()):
        first.function.merge_with_external_graph(second.function.graph, second.function.name)
        nodes = len(first.function.graph.nodes)
        while True:
            first.function.rebuild_graph()
            if len(first.function.graph.nodes) >= nodes:
                break
            nodes = len(first.function.graph.nodes)

    check_golden(generate_function(first.function, "merged"), "merge_psss_AC_ppss_AC.cpp", update_golden,
                 canonical_keys)
