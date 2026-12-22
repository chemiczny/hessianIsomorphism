# CLAUDE.md

Research code (2019–2022, author: Michał Glanowski) for optimizing auto-generated C++ that evaluates
derivatives of Gaussian (GTO) molecular integrals: mainly second derivatives (Hessians) of two-electron
integrals, plus gradients of overlap, kinetic and nuclear-attraction integrals. Those C++ files come from
"automateusz" (YACAS-based codegen, the `gto_d2_kit` / `gto_d1_kit` libraries of
[niedoida](https://github.com/niedoida/niedoida)). This code reads one such function, turns it into a
networkx DAG, removes duplicate work with canonical polynomial forms (CSE that accounts for
commutativity/associativity of `+` and `*`), optionally factors polynomials, and writes the function
back out as C++.

Comments and log messages are still mostly in Polish. `docs/docs.tex` ("Hesjanowy pamiętnik") is a
short research log; `TODO` lists ideas that were never done. Neither is tracked in git.

## Layout

```
hessopt/            the library (package)
  cpp_parser.py       CppParser: entry point (parse, rewrite_cpp_file, write_test, pickle save/load)
  graph_parser.py     GraphParser: C++ -> DAG, canonical keys, rebuild_graph, code generation, merging
  graph_optimizer.py  GraphOptimizer(GraphParser, GraphAnalyser): optimization passes
  graph_analyser.py   statistics/histograms (matplotlib imported lazily, optional)
  resubstitution.py   Resubstitution: optional pass, nodes re-expressed by pairs of existing nodes
  canonical.py        CanonicalForm + arithmetic, prime factory (data/primes.pickle)
  node_optimizer.py, form_manipulation.py, potential_forms.py   polynomial factoring helpers
scripts/            hard-coded driver scripts (no CLI; edit paths inside, run from the repo root)
benchmarks/         benchmark.py + README with method and recorded results
tests/              pytest suite (golden, numerical, unit), tests/data inputs, tests/golden outputs
legacy/             abandoned subgraph-mining approach; unmaintained, does not import
testData/           input archives (*.tar.xz) + one old sample; extracted dirs are gitignored
```

## Environment

```bash
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"        # hessopt (editable) + pytest, flake8, autopep8
#  or: .venv/bin/pip install -r requirements.txt -r requirements-dev.txt && .venv/bin/pip install -e .
```

- Benchmark timings drift between sessions on this machine (up to ~25%): compare variants only within one run.
- Python 3.12, networkx 3.x. `.vscode/settings.json` points VS Code at `.venv`.
- `matplotlib` (extra `[plot]`) is only needed by the plotting helpers.
- The library does not depend on the cwd (primes are loaded relative to the package). It does write
  `graph_parser.log` into the cwd (truncated on every `GraphParser` construction).
- Scripts use paths relative to the repo root (`testData/...`, output dirs): run them as
  `.venv/bin/python scripts/<name>.py` from the root.
- `hessopt/data/primes.pickle` holds the first 1,000,000 primes (made from `P-1000000.txt` by
  `scripts/pickle_primes.py`).

## Conventions

- PEP 8: snake_case functions/methods/attributes/variables, CapWords classes, max line length 120
  (`.flake8`, `pyproject.toml`). Run `.venv/bin/flake8 hessopt scripts tests benchmarks/benchmark.py`.
  There is known residual noise: long commented-out lines and unused locals in experimental code.
- Names are descriptive and in English. Vulgar or joke names are not allowed (they were removed:
  the generated test function is `<name>_optimized`, the test file is `optimized_test.cpp`).
- The name convention `x_to_y` is used for mappings (`key_to_unique_operator_nodes`, `variables_to_freeze`).
- Every change must keep `pytest` green. A pure refactor must not change `tests/golden/` at all.

## Pipeline (the code path that is actually used)

```
CppParser(cpp_file, variables_to_freeze)                       # hessopt/cpp_parser.py
  .parse()   -> skips lines until the first containing "void", then
                GraphOptimizer(file, line, variables_to_freeze)  # reads args + body into self.graph
                "standard procedure": rebuild_graph(); find_dead_ends();
                strong_division_reduction = True; rebuild_graph(); find_dead_ends()
                (skipped above CppParser.division_reduction_node_limit nodes; default None = always)
  .rewrite_cpp_file(out)   # copies header up to "void", then write_function_from_graph()
  .write_test(out, var_values, test_case="prediction"|"performance")
  .save_graph_function() / load_graph_function()   # pickle the whole GraphOptimizer
```

Driver scripts in `scripts/`:
- `parse_automateusz.py`: batch over `testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee*ey.cpp`
  → `automateuszParsedForm/` + `pickled/`, appends to `divisionReductionStatus.log`.
- `parse_kinetic_gradient.py`, `parse_overlap_gradient.py`, `parse_vne_gradient.py`: the same for d1 kits.
- `merge_graph_prototype.py`, `merge_d1_ee.py`: experimental merging of two functions' graphs into one.
- `profile_parsing.py` (cProfile → `parsing.profile`), `profile_parsing_memory.py` (tracemalloc).
- `niedoida_gradients/`: glues, optimizes, splits and reinstalls niedoida's `d_ee` gradient kernels (README there).
- `count_operations.py`, `analyse_asm.py`, `compare_overlap_gradient.py`, `compile_reference.sh`: analysis helpers.
- `hessopt/cpp_parser.py` `__main__`: one file → `optimized_test.cpp` correctness test.

`benchmarks/benchmark.py`: correctness at random points, plus run and compile time, original vs
optimized, under several compiler-flag scenarios. See `benchmarks/README.md` for usage, the rationale
for the scenarios (how niedoida compiles each kit) and recorded results. In short: d2 Hessians are
~3× faster in niedoida's real build (`#pragma GCC optimize("O0")`); the small d1 gradients
(`-O3 -ffast-math`) gain nothing with the default settings, but 1.2–2× with `reciprocal_keys` + resubstitution + DFS
order (`benchmarks/README.md`, "Exact number literals").
`benchmarks/compare_sympy.py` compares against `sympy.cse` (extra `[compare]`). on large d2 files hessopt is
1.3–1.5× faster than the `sympy.cse` output (small files: sympy wins at -O0, tie otherwise); `benchmarks/compare_form.py` compares against FORM `#optimize` (binary passed with
`--form`): hessopt wins on medium/large functions; FORM expands everything and its O2–O4 greedy step
scales ~cubically.
`benchmarks/libint/` compares the full ERI Hessian of a primitive (pp|ps) quartet with libint 2.14.1
(verified on all 78 components): best hessopt (6 blocks as one graph, DFS statement order, `-O3`) is on par
with libint (11.5 vs 11.3 µs; 13.1 µs in the default order). For (pp|pp) (`run.sh pppp`, `quartets.py`) libint is
1.7× faster than the best hessopt (19.6 vs 32.9 µs); one graph no longer helps there and takes 7–8 min / 6–7.5 GB
to compile at -O2/-O3. For (pp|ss) (`run.sh ppss`) hessopt is 1.7× faster than libint (3.08 vs 5.1 µs), 2.1× with
`reciprocal_keys` (2.48 µs); with `reciprocal_keys` the (pp|pp) gap to libint shrinks from 1.7× to 1.13× (23.1 vs
20.4 µs). (ds|ss) (`run.sh dsss`): automateusz emits d shells as 5 real solid harmonics (libint pure shells);
hessopt is 2.8–2.9× faster than libint.
`benchmarks/libint_gradient/` does the same for the full ERI gradient of a primitive (pp|ps) and (pp|pp) quartet
(niedoida's d1 code split as built, glued, hessopt; all agree with libint): for (pp|ps) hessopt is 1.85× faster
than libint, but only because of libint's fixed per-call cost; for (pp|pp) libint is 1.5× faster than the best
hessopt and 2.7× faster than niedoida as built. Per component, the McMurchie–Davidson Hessian code costs ~2×
the d1 gradient code.
`benchmarks/graph_potential/` estimates from the graph alone how much a better generator would save: automateusz + hessopt
Hessians look ~2× too large (for (pp|ss) the real saving is 53%), but replacing nodes by 1–2 operations on existing nodes
recovers only a few percent of it; the good generator uses different intermediates.
`benchmarks/greedy_extraction/` builds code bottom-up from the expanded (pp|ss) Hessian outputs: no output factors and
the outputs are linearly independent; the best greedy extraction (parts of one variable group preferred) needs 4559
operations, 3583 after hessopt, vs 3003 / ~2570 for the generator; other rules and construction orders do worse.
`benchmarks/compile_scaling.md` (open problem): at -O2/-O3 g++ time and memory grow superlinearly with function
size (ddsd 30k statements: 15 min, 8.5 GB; dpdd: out of memory); a naive split into functions compiles but runs 1.5–2× slower.
The automateusz input is McMurchie–Davidson with naive symbolic derivatives (see that README).

### Verifying a change (tests)

```bash
.venv/bin/pytest          # ~70 s, needs g++ for test_numerical.py
```

- `tests/data/`: small inputs (uncompressed, independent of the archives): d2_ee, d2_ne, d1 kinetic/ne/
  overlap/ee, and `synthetic_expressions.ey.cpp` with hand-written tricky expressions.
- `test_golden.py`: the regenerated C++ for every input, and for a two-function merge, must be
  **byte-identical** to `tests/golden/`, with both `canonical_keys` algebras. This is the guard for refactoring. Output is deterministic
  (checked under several `PYTHONHASHSEED`s). If a change is *meant* to alter the generated code, first
  make sure `test_numerical.py` passes, then run `pytest tests/test_golden.py --update-golden` and
  review the golden diff.
- `test_numerical.py`: compiles the original and the regenerated function with g++ (reusing
  `benchmarks/benchmark.py`'s driver) and compares every output at 64 random points. This stays valid
  when the optimizer legitimately changes its output.
- `test_canonical.py`, `test_expressions.py`, `test_node_optimizer.py`: unit tests for form arithmetic
  and keys (including the exact md5 key value), CSE on expressions, and the algebraic exactness of the
  factoring candidates (W = R + V·U).
- Known parser limitations are encoded as strict `xfail`s. Automateusz never emits these forms:
  unary minus before a *variable* after `*` or `/` (`a * - b`; the literal `* -2` works), and an
  identically zero difference of two equal nodes.
- Scripts are not covered by tests. After touching them, smoke-run them from a scratch directory with
  a `testData` symlink, so local outputs are not overwritten.

## Input format (fragile, line-based parser in `GraphParser.read_body`)

Expected shape of a `*.ey.cpp` file: one `void name(` function. Args are `const double x` /
`const double* const bs` (inputs) and `double* const d2eexx` (outputs: anything typed exactly
`double* const`). d1 and d2_ne kits also take `std::size_t matrix_size, Ai, Bi` and index outputs as
`gx[(Ai + i) * matrix_size + Bi + j]`. Body lines are `const double C123 = expr;` (an expression may
span up to 10 lines) and output updates `d2eexx[idx] += expr;` (up to 50 lines). Parsing depends on
the substrings `void`, `double`, `=`/`+=`, `//` and `}`; lines containing `//` are skipped. Any change
to the input style breaks it. Expressions use `+ - * /`, `std::pow`, `std::exp`, `std::sqrt`, `Pi`,
`bs[i]`, and numeric literals. `insert_expression_to_graph` / `parse_expression` / `get_next_node`
tokenize with `shlex` and a manual bracket stack. Unary minus is the usual source of bugs.

## Core concepts

**Canonical forms (`canonical.py`)** are the key idea:
- Every *atom* (input variable, frozen variable, or the result of a non-polynomial op such as `/`,
  `pow`, `exp`, `sqrt`) gets the next **prime number** from `CanonicalSubformFactory`.
- A monomial is the *product* of its atoms' primes (an int). Integer constants use monomial key `1`.
- `CanonicalForm.subforms` maps `{monomial_int: integer_coeff}`, i.e. a polynomial.
  `add_forms` / `subtract_forms` / `multiply_forms` / `reverse_form_sign` do the arithmetic.
  Divisibility and gcd of monomials are just integer `%` / `math.gcd`, which `node_optimizer.py` and
  `form_manipulation.py` use to factor polynomials.
- `generate_key()` = md5 of `str(sorted(subforms.items()))` as an int. md5 was chosen on purpose over
  Python `hash()` because of collisions/non-determinism (commit 4894ade).
- **Fingerprint keys (default).** `GraphParser.canonical_keys` (class attribute, set before parsing) selects the
  form algebra (`canonical.py`, "Form algebras"). `"fingerprint"` stores in `form` only the value of the
  polynomial at a fixed pseudo-random point mod 2^127−1 (`FingerprintForm`; atom value = `atom_fingerprint(prime)`,
  blake2b of the prime): sum/difference/product of keys mod P, O(1) per node, no expansions kept. Equal
  polynomials → equal keys; a collision needs degree/P ≈ 1e-37 bad luck (Schwartz–Zippel). `"expanded"` is the
  old exact `CanonicalForm` + md5. Both merge the same nodes, so the output is identical (the golden tests run in
  both). The expanded forms were ~93% of the parse time (str/sort/md5 of forms with up to ~10^4 terms) and most
  of the memory. The experimental passes that read `form.subforms` (node_optimizer, form_manipulation,
  potential_forms, greedy schemes, `dump_node_form_data`) need `"expanded"`.
- `key_to_unique_operator_nodes[key] → node` gives CSE: inserting an op whose form already exists
  returns the existing node. Ops without a canonical form are deduplicated through
  `not_canonical_key_to_node` (md5 of input keys + operator name).
- `variables_to_freeze` (typically `xAB..zCD, xP..zQ, p, q`) turns intermediate variables into fresh
  atoms so their expansions don't blow up polynomial size.
- `strong_division_reduction` additionally gives canonical treatment to `/` (in
  `insert_new_asymmetric_operator`).
- `GraphParser.max_expanded_power` (class attribute, default 2): `std::pow(x, n)` with an integer literal
  2 ≤ n ≤ this value is parsed as the product `x*...*x`, so squares join the canonical forms
  (`(xA-xB)^2` == `(xB-xA)^2`). Set it to 0 to keep `pow` an opaque atom (`benchmark.py --max-expanded-power`).
- `GraphParser.reciprocal_keys` (class attribute, default `False`, experimental, fingerprint keys only): `1/x`
  gets the key `inverse(key(x)) mod P` instead of a fresh atom, so forms become rational functions:
  `1/(p*p)` == `(1/p)*(1/p)`, `1/(2p)` == `(1/2)*(1/p)`, `(a*b)/b` == `a`; `std::pow(x, -n)` (integer literal
  n ≤ `max_expanded_power`) is parsed as `(1/x)^n`. Without it every distinct denominator (`1/p`, `1/(p*p)`,
  `1/(2p)`, `pow(2p, -1)`, `1/(p(p+q))`, …) is an unrelated atom. It cuts the operation count by 21–32% on d2
  inputs (merged (pp|ss): 11 254 → 8 055; (pp|pp) blocks: −41%) and ~2% on d1. Not the default yet, so the golden files are unchanged;
  `test_numerical.py` checks it on every input.
- Number literals are exact: `2.` and `2.0` are parsed as the integer `2`, and other decimals (`0.5`, `2.25`) stay in the
  code as written but get their exact rational value as form (`create_input_form`), so `0.5*a + 0.5*a` == `a`. With
  `reciprocal_keys` they also match quotients (`0.5` == `1/2`). In the expanded algebra coefficients can then be
  `Fraction`s, which the experimental passes based on `math.gcd` do not support.
- `CppParser.resubstitution` (class attribute, default `False`, experimental, needs numpy:
  extra `[resub]`): after the standard procedure `GraphOptimizer.resubstitute()` (`resubstitution.py`) redefines a
  node as `A + B`, `A - B` or `A * B` of two existing nodes when that is cheaper than the operations used only by
  that node; these are then dead and removed. Pairs are found by value at a random point (numpy search mod a 31-bit
  prime, confirmed mod 2^127−1). On top of `reciprocal_keys`: −12 to −17% operations and −6 to −15% run time on
  merged d2 quartets, only ~3% operations on d1. Quadratic in the graph size (merged (pp|pp): ~7 min).
  `benchmark.py --resubstitution`, `tests/test_resubstitution.py`, results in `benchmarks/libint/README.md`.
- `GraphParser.emit_order` (class attribute, read at write time, default `"topological"`): statement order of
  `write_function_from_graph` (`emission_order()`). `"dfs"` emits each output right after the inputs it still
  needs: same statements, fewer live values; 4–12% faster at `-O2`/`-O3`, 20–25% slower at `-O0`
  (`benchmark.py --emit-order`, `benchmarks/libint/README.md`). `write_function_from_graph` mutates the graph
  (renames, inlining), so write each variant from a fresh parse or a `copy.deepcopy` of the function.

**Graph attributes** (nx.DiGraph; edges go from inputs to consumers):
- node `kind`: `input` | `integer` | `middle` | `output`
- `operator`, `fix` (`infix`, `prefix_brackets`, …), `symmetric`, `level`
- `form` (CanonicalForm; deleted once no longer needed, to save memory), `canonical_key`
- `variable` (C++ name), `variables` (list of output slots such as `d2eexx[3]`), `eq` (`=` or `+=`),
  `new_definition`
- `origin` (set of function names, for merging)
- edge `fold` = multiplicity of an input (e.g. `x*x`)
- Node names look like `+12op`, `*3op`, `/7op`. `"Pi"` and `"1"` always exist.

`rebuild_graph()` re-inserts every node in topological order into a fresh graph. Doing so
re-canonicalizes and merges newly detected duplicates. Calling it repeatedly until the node count stops
shrinking is the "convergence" loop in the merge scripts.

Most passes in `graph_optimizer.py` (greedy schemes, clusters, bracket simplification, potential
forms, `multiply_nodes`) are experimental and are called only from the commented-out lines in
`CppParser.parse`. `potential_forms.py` and parts of `node_optimizer.py` serve those passes only.

## Input data

Input C++ is versioned as compressed archives. Extract them into `testData/` (the extracted dirs are
gitignored):

```
tar -C testData -xJf testData/inputs_d2_ee_optimized.tar.xz   # ~300 MB, 192 files
tar -C testData -xJf testData/inputs_d1_gradients.tar.xz       # d1_ee, kinetic/overlap/vne gradients, mergingData
```

- `testData/automateusz_cpp_backup_low_level_optimized_ey/` (d2_ee_*, 2019-06, plus one
  `*_ACrenamed` file for merge tests) is **the canonical starting point**, the "low level optimized"
  automateusz output. The driver scripts read from it, and the "before" numbers in `docs.tex` come
  from it. The biggest files (`dddd_*`) are 24–31 MB. In niedoida these are split per Hessian
  component (`*_xx`, `*_xy`, …).
- `testData/d2_ee_ppps_AA.ey.cpp` (tracked, uncompressed) is an **older, non-optimized** generation
  (2019-05, ~1.6× more `*`, 3× more `pow`). It is fine as a parser smoke test, but don't use it as a
  performance baseline.
- `testData/d1_ee` is the **current** niedoida `d_ee` gradient code (same on niedoida `dev` and `master`),
  glued into one function per file. In niedoida (`gto_d1_kit/src/d_ee_<shells>_<X>N.ey.cpp`) each gradient
  is split into stages, each a separate function in its own file: `A0` `*_ints` → `A1` `*_vr` → `A2` `*_et`
  → `A3` `*_hr` (by the names: integrals, vertical, electron-transfer and horizontal recurrence). Each
  stage is straight-line code with no loops or recursive calls (the recurrences were unrolled at generation
  time) and passes its results to the next one in a local array (`g[]`, `vrx[]`, `etx[]`, `hrx[]`). `A4` is
  the driver that calls the stages and does `gx[i] += hrx[i]`, and `A5` loops over primitives and calls `A4`.
  Checked for `d_ee_ppps_A4`: all 497 definitions and all 81 output updates of the glued file are
  identical to those in `A0`–`A4`, with the same `C…` names. The split was made to make compilation easier.
- An even older full set (`testData/latest/`, 831 MB) and the compiled reference library
  (`automateusz_lib_reference/`, used by `scripts/compile_reference.sh`) were deliberately left out.

## Repo hygiene notes

- Generated outputs (`*ParsedForm/`, `pickled/`, `*.pickle` except `primes.pickle`,
  `optimized_test.cpp`, `a.out`, logs, profiles, `benchmarks/build/`) are gitignored. Don't commit
  outputs or uncompressed data.
- Pickles store whole `GraphOptimizer` objects: graphs pickled before the PEP 8 rename (module and
  attribute names changed) cannot be loaded anymore.
