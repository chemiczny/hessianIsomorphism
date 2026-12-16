# CLAUDE.md

Research code (2019–2022, author: Michał Glanowski) for optimizing auto-generated C++ that evaluates
derivatives of Gaussian (GTO) molecular integrals: mainly second derivatives (Hessians) of two-electron
integrals, plus gradients of overlap, kinetic and nuclear-attraction integrals. Those C++ files come from
"automateusz" (YACAS-based codegen, the `gto_d2_kit` / `gto_d1_kit` libraries). This code reads one
such function, turns it into a networkx DAG, removes duplicate work with canonical polynomial forms
(CSE that accounts for commutativity/associativity of `+` and `*`), optionally factors polynomials,
and writes the function back out as C++.

Comments, log messages and docs are mostly in Polish. `docs/docs.tex` ("Hesjanowy pamiętnik") is a
short research log with operation counts before and after, and the asm analysis. `TODO` lists ideas that
were never done.

## Environment

- Plain Python 3 scripts. No package and no test suite.
- Virtualenv in `.venv/` (Python 3.12, networkx 3.x). Set it up with
  `python3 -m venv .venv && .venv/bin/pip install -r requirements.txt`, then run scripts with
  `.venv/bin/python <script>.py`. `.vscode/settings.json` points VS Code at this interpreter.
- `matplotlib` is only needed by the plotting helpers (those imports are currently commented out).
- Verified 2026-12: `testData/d2_ee_ppps_AA.ey.cpp` goes through parse + writeTest → g++ with
  `Tests failed: 0` (243 values).
- **Run from the repo root.** Several paths are relative to the working directory:
  `primes.pickle` (opened in `CanonicalSubformFactory.__init__`), `graphParser.log` (truncated
  every time a `GraphParser` is constructed), `testData/...`, and the output dirs.
- `primes.pickle` holds the first 1,000,000 primes, made from `P-1000000.txt` by `picklePrimes.py`.

## Pipeline (the code path that is actually used)

```
CppParser(cppFile, variables2freeze)        # CppParser.py
  .parse()       -> skips lines until the first containing "void", then
                    GraphOptimizer(file, line, variables2freeze)  # reads args + body into self.graph
                    "standard procedure": rebuildGraph(); findDeadEnds();
                    if < 300000 nodes: strongDivisionReduction = True; rebuildGraph(); findDeadEnds()
  .rewriteCppFile(out)   # copies header up to "void", then writeFunctionFromGraph()
  .writeTest(out, varValues, testCase="prediction"|"performance")
  .saveGraphFunction() / loadGraphFunction()   # pickle the whole GraphOptimizer
```

Driver scripts are hard-coded with no CLI. Edit the paths inside them, then run them:
- `parseAutomateusz.py`: batch over `testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee*ey.cpp`
  → `automateuszParsedForm/` + `pickled/`, appends to `divisionReductionStatus.log`.
  (The working copy has a debug `[133:]` slice + `break`. Check before running.)
- `parseKineticGradient.py`, `parseOverlapGradient.py`, `parseVneGradient.py`: same idea for d1 kits.
- `CppParser.py` `__main__`: one file → `dupa.cpp` correctness test.
- `mergeGraphPrototype.py`, `merge_d1_ee.py`: experimental merging of two functions' graphs into one.
- `graphParsingProfile.py` (cProfile → `parsing.profile`), `graphParsingProfileMalloc.py` (tracemalloc).
- `benchmarks/benchmark.py`: correctness at random points, plus run and compile time, original vs
  optimized, under several compiler-flag scenarios. See `benchmarks/README.md` for usage, the
  rationale for the scenarios (how niedoida compiles each kit) and recorded results.

### Verifying a change

There are no unit tests. To check correctness end to end:
1. `writeTest("dupa.cpp", varValues, "prediction")` emits C++ with the **original** function (copied
   verbatim) and the **regenerated** one renamed to `dupa`, plus a `main` that compares every output
   element (relative tolerance 1e-6, skipping |ref| < 1e-8).
2. `g++ dupa.cpp && ./a.out` → expect `Tests failed: 0`.

`varValues` must give every input argument a value, and no variable name may be a substring of another
(the index expressions are evaluated with `str.replace` + `eval`). The standard d2_ee `varValues`
dict is copy-pasted across scripts. `"performance"` mode times 1M calls of each instead.
`compileReference.sh` links against `automateusz_lib_reference/` (`libgto_d2_kit.a` + headers).

## Input format (fragile, line-based parser in `GraphParser.readBody`)

Expected shape of a `*.ey.cpp` file: one `void name(` function. Args are `const double x` /
`const double* const bs` (inputs) and `double* const d2eexx` (outputs: anything typed exactly
`double* const`). Body lines are `const double C123 = expr;` (an expression may span up to 10 lines)
and output updates `d2eexx[idx] += expr;` (up to 50 lines). Parsing depends on the substrings `void`,
`double`, `=`/`+=`, `//` and `}`. Any change to the input style breaks it. Expressions use
`+ - * /`, `std::pow`, `std::exp`, `std::sqrt`, `Pi`, `bs[i]`, and numeric literals.
`insertExpression2Graph` / `parseExpression` / `getNextNode` tokenize with `shlex` and a manual
bracket stack. Unary minus is the usual source of bugs (see the uncommitted diff in `graphParser.py`).

## Core concepts

**Class layout:** `GraphOptimizer(GraphParser, GraphAnalyser)`.
- `graphParser.py`: parsing, node insertion, canonical keys, `rebuildGraph`, `writeFunctionFromGraph`,
  graph merging (`mergeWithExternalGraph`, `markNodesOrigin`, `analyseOrigin`).
- `graphOptimizer.py`: optimization passes (`findDeadEnds`, greedy schemes, clusters, bracket
  simplification, potential-form bookkeeping). Most passes are experimental and are called only from
  the commented-out lines in `CppParser.parse`.
- `graphAnalyser.py`: histograms and statistics only.

**Canonical forms (`canonical.py`)** are the key idea:
- Every *atom* (input variable, frozen variable, or the result of a non-polynomial op such as `/`,
  `pow`, `exp`, `sqrt`) gets the next **prime number** from `CanonicalSubformFactory`.
- A monomial is the *product* of its atoms' primes (an int). Integer constants use monomial key `1`.
- `CanonicalForm.subforms` maps `{monomial_int: integer_coeff}`, i.e. a polynomial.
  `addForms` / `subtractForms` / `multiplyForms` / `reverseFormSign` do the arithmetic. Divisibility and
  gcd of monomials are just integer `%` / `math.gcd`, which `nodeOptimizer.py` and
  `formManipulation.py` use to factor polynomials.
- `generateKey()` = md5 of `str(sorted(subforms.items()))` as an int. md5 was chosen on purpose over
  Python `hash()` because of collisions/non-determinism (commit 4894ade).
- `key2uniqueOperatorNodes[key] → node` gives CSE: inserting an op whose form already exists returns
  the existing node. Ops without a canonical form are deduplicated through `notCanonicalKey2Node`
  (md5 of input keys + operator name).
- `variables2freeze` (typically `xAB..zCD, xP..zQ, p, q`) turns intermediate variables into fresh
  atoms so their expansions don't blow up polynomial size.
- `strongDivisionReduction` additionally gives canonical treatment to `/` (in
  `insertNewAssimetricOperator`).

**Graph attributes** (nx.DiGraph; edges go from inputs to consumers):
- node `kind`: `input` | `integer` | `middle` | `output`
- `operator`, `fix` (`infix`, `prefixBrackets`, …), `symmetric`, `level`
- `form` (CanonicalForm; deleted once no longer needed, to save memory), `canonicalKey`
- `variable` (C++ name), `variables` (list of output slots such as `d2eexx[3]`), `eq` (`=` or `+=`)
- `origin` (set of function names, for merging)
- edge `fold` = multiplicity of an input (e.g. `x*x`)
- Node names look like `+12op`, `*3op`, `/7op`. `"Pi"` and `"1"` always exist.

`rebuildGraph()` re-inserts every node in topological order into a fresh graph. Doing so
re-canonicalizes and merges newly detected duplicates. Calling it repeatedly until the node count stops
shrinking is the "convergence" loop in the merge scripts.

## Legacy / dead code

- `isomorphCollection.py`, `keyGenerator.py`, `subgraphMiner.py`, `miningProfile.py`: the original
  "hessian isomorphism" approach (frequent subgraph mining, gSpan; papers in `papers/`). Abandoned.
  `keyGenerator.py` imports `CanonicalSubform`, which no longer exists, so it does not import.
- `analyseASM.py`, `countOperations.py`, `cppTests/`: counting operations/asm instructions in the
  generated code.
- `potentialForms.py`, `nodeOptimizer.py`: global greedy factoring (`greedySchemeGlobal`, etc.), not
  part of the standard procedure.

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
  from it. The biggest files (`dddd_*`) are 24–31 MB.
- `testData/d2_ee_ppps_AA.ey.cpp` (tracked, uncompressed) is an **older, non-optimized** generation
  (2019-05, ~1.6× more `*`, 3× more `pow`). It is fine as a parser smoke test, but don't use it as a
  performance baseline.
- An even older full set (`testData/latest/`, 831 MB) and the compiled reference library
  (`automateusz_lib_reference/`, used by `compileReference.sh`) were deliberately left out of the repo.

## Repo hygiene notes

- Generated outputs (`*ParsedForm/`, `pickled/`, `*.pickle` except `primes.pickle`, `dupa.cpp`,
  `a.out`, logs, profiles) are gitignored. Don't commit outputs or uncompressed data.
- `dupa.cpp` / function name `dupa` is the scratch test harness name, used throughout.
- Pickles store whole `GraphOptimizer` objects, so renaming modules or classes breaks loading them.
