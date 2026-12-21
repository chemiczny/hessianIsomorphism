#!/usr/bin/env python3
"""Correctness check and benchmark: original automateusz function vs the graph-optimized one.

For every input ``*.ey.cpp`` file this script:

1. parses and optimizes the function with ``CppParser`` (the standard procedure),
2. writes the original function (verbatim) and the regenerated one into two
   separate translation units, so the compiler cannot inline them into the
   benchmark loop or optimize across them,
3. generates a C++ driver that
   - checks every output element at ``--points`` random input points, and
   - times both functions (median of 7 repetitions, auto-calibrated batch size),
4. compiles and runs the driver for each compiler-flag scenario and prints a table.

Run it from the repo root with the project virtualenv, for example::

    .venv/bin/python benchmarks/benchmark.py \\
        testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_ppps_AA.ey.cpp

Scenarios are given as ``label:reference flags:optimized flags``. The default
set reproduces the configurations discussed in the README of this directory.
"""

import argparse
import contextlib
import io
import json
import re
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

DEFAULT_FROZEN = ["xAB", "yAB", "zAB", "xCD", "yCD", "zCD",
                  "xP", "yP", "zP", "xQ", "yQ", "zQ", "p", "q"]

DEFAULT_SCENARIOS = [
    # niedoida gto_d2_kit: every source starts with #pragma GCC optimize("O0"),
    # the project adds -ffast-math globally.
    "d2-production:-O0 -ffast-math:-O0 -ffast-math",
    "O2:-O2:-O2",
    # niedoida gto_d1_kit: Release build (-O3) + global -ffast-math.
    "d1-production:-O3 -ffast-math:-O3 -ffast-math",
]

# Scalar arguments that are Gaussian exponents or contraction coefficients:
# they must be positive. Everything else (coordinates) is drawn from [-2, 2].
POSITIVE_SCALARS = {"ae", "be", "ce", "de", "cc"}

# Values for integer (std::size_t) arguments of d1 kits: output index is
# (Ai + i) * matrix_size + Bi + j.
SIZE_T_VALUES = {"matrix_size": 16, "Ai": 0, "Bi": 0}

OPS = {
    "*": r"\*",
    "/": r"/",
    "+": r"\+",
    "-": r"-",
    "pow": r"std::pow",
    "exp": r"std::exp",
    "sqrt": r"std::sqrt",
}

HEADER = """#include <cmath>
#include <cstddef>
namespace { const double Pi = M_PI; }
"""


def extract_function(source_text, function_name, new_name):
    """Return the original function definition, renamed, as it appears in the source."""
    start = source_text.index("void " + function_name)
    depth, position = 0, source_text.index("{", start)
    # match braces: some generators indent the whole function, so "}" is not at column 0
    for position in range(position, len(source_text)):
        depth += {"{": 1, "}": -1}.get(source_text[position], 0)
        if depth == 0:
            break
    text = source_text[start:position + 1]
    return text.replace("void " + function_name, "void " + new_name, 1) + "\n"


def count_ops(function_text):
    body = function_text[function_text.index("{"):]
    return {name: len(re.findall(pattern, body)) for name, pattern in OPS.items()}


def classify_arguments(function):
    """Split the parsed signature into the categories the C++ driver needs."""
    args = []
    for arg in function.arguments:
        if arg.name in function.outputs:
            kind = "output"
        elif "size_t" in arg.type:
            kind = "size_t"
        elif "*" in arg.type:
            kind = "input_array"
        else:
            kind = "positive" if arg.name in POSITIVE_SCALARS else "coordinate"
        args.append((arg.name, kind))
    return args


def output_sizes(function):
    sizes = {}
    for name in function.outputs:
        indexes = [eval(expr, {}, dict(SIZE_T_VALUES)) for expr in function.output_indexes[name]]
        sizes[name] = max(indexes) + 1
    return sizes


def generate_driver(args, sizes):
    scalars = [name for name, kind in args if kind in ("positive", "coordinate")]
    positive = ["1" if kind == "positive" else "0" for _, kind in args if kind in ("positive", "coordinate")]
    outputs = [name for name, kind in args if kind == "output"]

    def prototype():
        types = []
        for _, kind in args:
            types.append({"output": "double*", "size_t": "std::size_t",
                          "input_array": "const double*"}.get(kind, "double"))
        return ", ".join(types)

    def call(function_name, prefix):
        parts = []
        scalar_index = 0
        for name, kind in args:
            if kind == "output":
                parts.append(f"{prefix}_{name}")
            elif kind == "size_t":
                parts.append(str(SIZE_T_VALUES[name]))
            elif kind == "input_array":
                parts.append("&arrays[(t % M) * ARRAY_LEN]")
            else:
                parts.append(f"scalars[(t % M) * NS + {scalar_index}]")
                scalar_index += 1
        return f"{function_name}({', '.join(parts)});"

    declare = "\n".join(
        f"  double ref_{o}[{sizes[o]}], opt_{o}[{sizes[o]}];" for o in outputs)
    zero = "\n".join(
        f"    std::fill(ref_{o}, ref_{o} + {sizes[o]}, 0.0); std::fill(opt_{o}, opt_{o} + {sizes[o]}, 0.0);"
        for o in outputs)
    scale = "\n".join(
        f"    for (int i = 0; i < {sizes[o]}; ++i) scale = std::max(scale, std::abs(ref_{o}[i]));"
        for o in outputs)
    compare = "\n".join(
        f"    for (int i = 0; i < {sizes[o]}; ++i) check(ref_{o}[i], opt_{o}[i], scale);"
        for o in outputs)
    sink_output = outputs[0]

    return f"""#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

void reference_impl({prototype()});
void optimized_impl({prototype()});

static const int M = 1024;
static const int NS = {max(len(scalars), 1)};
static const int ARRAY_LEN = 16;
static const bool POSITIVE[] = {{{", ".join(positive) or "0"}}};

static std::vector<double> scalars(M * NS), arrays(M * ARRAY_LEN);
static long compared = 0, near_zero = 0, failures = 0;
static double max_rel = 0.0, max_abs_scaled = 0.0;

static void check(double ref, double opt, double scale) {{
    const double diff = std::abs(ref - opt);
    max_abs_scaled = std::max(max_abs_scaled, diff / scale);
    if (std::abs(ref) > 1e-10 * scale) {{
        ++compared;
        const double rel = diff / std::abs(ref);
        max_rel = std::max(max_rel, rel);
        if (rel > 1e-8) ++failures;
    }} else {{
        ++near_zero;
        if (diff > 1e-10 * scale) ++failures;
    }}
}}

int main(int argc, char** argv) {{
    const int points = std::min(argc > 1 ? std::atoi(argv[1]) : M, M);
    const bool timing = argc > 2 ? std::atoi(argv[2]) != 0 : true;
    std::mt19937_64 gen(7);
    std::uniform_real_distribution<double> positive(0.2, 3.0), coordinate(-2.0, 2.0), boys(0.05, 1.5);
    for (int t = 0; t < M; ++t) {{
        for (int j = 0; j < NS; ++j) scalars[t * NS + j] = POSITIVE[j] ? positive(gen) : coordinate(gen);
        for (int j = 0; j < ARRAY_LEN; ++j) arrays[t * ARRAY_LEN + j] = boys(gen);
    }}
{declare}

    for (int t = 0; t < points; ++t) {{
{zero}
        {call("reference_impl", "ref")}
        {call("optimized_impl", "opt")}
        double scale = 1e-300;
{scale}
{compare}
    }}
    std::printf("{{\\"points\\": %d, \\"compared\\": %ld, \\"near_zero\\": %ld, \\"failures\\": %ld, "
                "\\"max_rel\\": %.3e, \\"max_abs_scaled\\": %.3e", points, compared, near_zero, failures,
                max_rel, max_abs_scaled);
    if (!timing) {{
        std::printf(", \\"sink\\": 0}}\\n");
        return 0;
    }}

    double sink = 0.0;
    for (int variant = 0; variant < 2; ++variant) {{
        auto run = [&](int n) {{
            auto start = std::chrono::steady_clock::now();
            for (int t = 0; t < n; ++t) {{
                if (variant == 0) {{ {call("reference_impl", "ref")} }}
                else {{ {call("optimized_impl", "ref")} }}
                sink += ref_{sink_output}[t % {sizes[sink_output]}];
            }}
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }};
        // calibrate: one repetition should take about 0.2 s
        int n = 1;
        while (run(n) < 0.02 && n < (1 << 26)) n *= 2;
        n = std::max(1, int(n * 0.2 / std::max(run(n), 1e-9)));
        std::vector<double> times;
        for (int rep = 0; rep < 7; ++rep) times.push_back(run(n) / n * 1e6);
        std::sort(times.begin(), times.end());
        std::printf(", \\"%s_us\\": %.4f, \\"%s_us_min\\": %.4f", variant ? "optimized" : "reference",
                    times[3], variant ? "optimized" : "reference", times[0]);
    }}
    std::printf(", \\"sink\\": %g}}\\n", sink == 42.0 ? 1.0 : 0.0);
    return 0;
}}
"""


def compile_object(source, output, flags):
    start = time.perf_counter()
    subprocess.run(["g++", *flags.split(), "-c", str(source), "-o", str(output)], check=True)
    return time.perf_counter() - start


def benchmark_file(path, args):
    from hessopt.cpp_parser import CppParser
    from hessopt.graph_parser import GraphParser
    if args.max_expanded_power is not None:
        GraphParser.max_expanded_power = args.max_expanded_power
    GraphParser.emit_order = args.emit_order
    GraphParser.reciprocal_keys = args.reciprocal_keys
    CppParser.resubstitution = args.resubstitution
    GraphParser.canonical_keys = args.canonical_keys

    workdir = Path(args.workdir) / path.name.replace(".ey.cpp", "")
    workdir.mkdir(parents=True, exist_ok=True)

    start = time.perf_counter()
    parser = CppParser(str(path), variables_to_freeze=set(args.freeze))
    with contextlib.redirect_stdout(io.StringIO()):  # the parser is very chatty
        parser.parse()
    parse_seconds = time.perf_counter() - start
    function = parser.function

    reference = extract_function(path.read_text(), function.name, "reference_impl")
    (workdir / "reference.cpp").write_text(HEADER + reference)
    with open(workdir / "optimized.cpp", "w") as handle:
        handle.write(HEADER)
        with contextlib.redirect_stdout(io.StringIO()):
            function.write_function_from_graph("optimized_impl", handle)
    optimized = (workdir / "optimized.cpp").read_text()

    function_args = classify_arguments(function)
    (workdir / "driver.cpp").write_text(generate_driver(function_args, output_sizes(function)))
    subprocess.run(["g++", "-O2", "-c", str(workdir / "driver.cpp"), "-o", str(workdir / "driver.o")],
                   check=True)

    result = {
        "file": str(path),
        "bytes": path.stat().st_size,
        "parse_seconds": round(parse_seconds, 2),
        "nodes": len(function.graph.nodes),
        "ops_reference": count_ops(reference),
        "ops_optimized": count_ops(optimized),
        "scenarios": [],
    }

    for scenario in args.scenarios:
        label, reference_flags, optimized_flags = scenario.split(":")
        ref_compile = compile_object(workdir / "reference.cpp", workdir / "reference.o", reference_flags)
        opt_compile = compile_object(workdir / "optimized.cpp", workdir / "optimized.o", optimized_flags)
        subprocess.run(["g++", str(workdir / "driver.o"), str(workdir / "reference.o"),
                        str(workdir / "optimized.o"), "-o", str(workdir / "driver")], check=True)
        run = subprocess.run([str(workdir / "driver"), str(args.points)], check=True,
                             capture_output=True, text=True)
        measurement = json.loads(run.stdout)
        measurement.pop("sink")
        measurement.update(label=label, reference_flags=reference_flags, optimized_flags=optimized_flags,
                           reference_compile_seconds=round(ref_compile, 2),
                           optimized_compile_seconds=round(opt_compile, 2),
                           speedup=round(measurement["reference_us"] / measurement["optimized_us"], 2))
        result["scenarios"].append(measurement)
    return result


def print_report(results):
    for result in results:
        ref, opt = result["ops_reference"], result["ops_optimized"]
        print(f"\n## {Path(result['file']).name}  ({result['bytes'] / 1024:.0f} KB, "
              f"parse+optimize {result['parse_seconds']} s, {result['nodes']} nodes)")
        print("ops reference -> optimized: " + ", ".join(
            f"{name} {ref[name]}->{opt[name]}" for name in OPS))
        print("| scenario | reference flags | optimized flags | failures / compared | max rel | "
              "reference us | optimized us | speedup | compile s (ref/opt) |")
        print("|---|---|---|---|---|---|---|---|---|")
        for s in result["scenarios"]:
            print(f"| {s['label']} | `{s['reference_flags']}` | `{s['optimized_flags']}` | "
                  f"{s['failures']} / {s['compared']} | {s['max_rel']:.1e} | {s['reference_us']:.3f} | "
                  f"{s['optimized_us']:.3f} | **{s['speedup']}x** | "
                  f"{s['reference_compile_seconds']} / {s['optimized_compile_seconds']} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("files", nargs="+", type=Path, help="automateusz *.ey.cpp input files")
    parser.add_argument("--scenario", dest="scenarios", action="append",
                        help="'label:reference flags:optimized flags' (repeatable)")
    parser.add_argument("--freeze", default=",".join(DEFAULT_FROZEN),
                        help="comma-separated variables to freeze (empty string: none)")
    parser.add_argument("--points", type=int, default=1024, help="random points for the correctness check")
    parser.add_argument("--workdir", default=str(REPO_ROOT / "benchmarks" / "build"),
                        help="where generated C++ and binaries go")
    parser.add_argument("--json", type=Path, help="also write raw results to this JSON file")
    parser.add_argument("--max-expanded-power", type=int,
                        help="override GraphParser.max_expanded_power (0 = keep std::pow as an atom)")
    parser.add_argument("--reciprocal-keys", action="store_true", help="set GraphParser.reciprocal_keys")
    parser.add_argument("--resubstitution", action="store_true", help="set CppParser.resubstitution")
    parser.add_argument("--emit-order", choices=["topological", "dfs"], default="topological",
                        help="statement order of the optimized function (GraphParser.emit_order)")
    parser.add_argument("--canonical-keys", choices=["fingerprint", "expanded"], default="fingerprint",
                        help="how canonical keys are computed (GraphParser.canonical_keys); same output")
    args = parser.parse_args()

    args.scenarios = args.scenarios or DEFAULT_SCENARIOS
    args.freeze = [v for v in args.freeze.split(",") if v]
    args.workdir = str(Path(args.workdir).resolve())
    files = [path.resolve() for path in args.files]

    sys.path.insert(0, str(REPO_ROOT))  # works from a checkout even without `pip install -e .`

    results = []
    for path in files:
        print(f"... {path.name}", file=sys.stderr)
        results.append(benchmark_file(path, args))

    print_report(results)
    if args.json:
        args.json.write_text(json.dumps(results, indent=2))

    if any(s["failures"] for r in results for s in r["scenarios"]):
        sys.exit("correctness check FAILED")


if __name__ == "__main__":
    main()
