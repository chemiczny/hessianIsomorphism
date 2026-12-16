"""Shared helpers for the test suite: parsing test inputs and the g++ round trip."""

import contextlib
import io
import json
import shutil
import subprocess
from pathlib import Path

import benchmark  # benchmarks/benchmark.py, put on sys.path by conftest.py
from hessopt.cpp_parser import CppParser

TESTS_DIR = Path(__file__).resolve().parent
DATA_DIR = TESTS_DIR / "data"
GOLDEN_DIR = TESTS_DIR / "golden"

# Standard set of atomized variables used for d2 files (and harmless for others).
FROZEN_D2 = frozenset(["xAB", "yAB", "zAB", "xCD", "yCD", "zCD",
                       "xP", "yP", "zP", "xQ", "yQ", "zQ", "p", "q"])

# Every input in tests/data, parsed with the standard procedure.
CASES = sorted(path.name.replace(".ey.cpp", "") for path in DATA_DIR.glob("*.ey.cpp"))

GXX = shutil.which("g++")


def parse(name, freeze=FROZEN_D2):
    """Parse tests/data/<name>.ey.cpp with the standard procedure, silencing the parser output."""
    parser = CppParser(str(DATA_DIR / f"{name}.ey.cpp"), variables_to_freeze=set(freeze))
    with contextlib.redirect_stdout(io.StringIO()):
        parser.parse()
    return parser


def regenerate(parser, destination):
    """Write the full optimized C++ file (header + function) the way the driver scripts do."""
    with contextlib.redirect_stdout(io.StringIO()):
        parser.rewrite_cpp_file(str(destination))
    return Path(destination).read_text()


def generate_function(function, name):
    buffer = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()):
        function.write_function_from_graph(name, buffer)
    return buffer.getvalue()


def compile_and_compare(source_path, function, workdir, points=64, flags="-O0"):
    """Compile the original and regenerated function with g++ and compare all outputs.

    Returns the correctness record printed by the benchmark driver
    (points, compared, near_zero, failures, max_rel, max_abs_scaled).
    """
    workdir = Path(workdir)
    reference = benchmark.extract_function(Path(source_path).read_text(), function.name, "reference_impl")
    (workdir / "reference.cpp").write_text(benchmark.HEADER + reference)
    (workdir / "optimized.cpp").write_text(benchmark.HEADER + generate_function(function, "optimized_impl"))
    (workdir / "driver.cpp").write_text(
        benchmark.generate_driver(benchmark.classify_arguments(function), benchmark.output_sizes(function)))
    sources = [workdir / "driver.cpp", workdir / "reference.cpp", workdir / "optimized.cpp"]
    subprocess.run([GXX, *flags.split(), *map(str, sources), "-o", str(workdir / "driver")], check=True)
    run = subprocess.run([str(workdir / "driver"), str(points), "0"], check=True, capture_output=True, text=True)
    return json.loads(run.stdout)
