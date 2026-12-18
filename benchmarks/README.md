# Benchmarks

`benchmark.py` compares the original automateusz function with the graph-optimized one. It checks
correctness at random points and measures run time and compile time for several sets of compiler
flags.

```bash
# from the repo root, with inputs extracted (see CLAUDE.md, "Input data")
.venv/bin/python benchmarks/benchmark.py \
    testData/automateusz_cpp_backup_low_level_optimized_ey/d2_ee_ppps_AA.ey.cpp \
    testData/kineticGradients/d_kinetic5.ey.cpp \
    --json results.json
```

Options:

- `--scenario 'label:reference flags:optimized flags'` (repeatable) replaces the default scenarios.
- `--freeze a,b,c` sets the variables to atomize. The default is the standard d2 set
  `xAB..zCD, xP..zQ, p, q`; names that a file doesn't use are ignored.
- `--points N` sets the number of random points for the correctness check (default 1024).
- `--workdir DIR` sets where generated C++ and binaries go (default `benchmarks/build/`, gitignored).

The script exits with a non-zero status if any output differs by more than a relative 1e-8, or by
more than 1e-10 × (largest output) for near-zero values.

## How it measures

- The reference function (copied verbatim from the input), the optimized function and the driver
  are compiled as **separate translation units**. This stops the compiler from inlining the
  functions into the loop or constant-propagating the inputs.
- Inputs are 1024 pre-generated random points. Exponents and contraction coefficients come from
  [0.2, 3]; coordinates from [-2, 2]; Boys-function values (`bs`) from [0.05, 1.5].
- Time per call is the median of 7 repetitions. Each repetition is auto-calibrated to about 0.2 s.
- The reported operation counts are character counts in the function body (`*`, `/`, `+`, `-`,
  `std::pow`, …). They are approximate, but comparable between the two versions.

## Default scenarios and why

How niedoida (https://github.com/niedoida/niedoida, branch `dev`) builds these kits:

| Kit | How niedoida compiles it | Scenario |
|---|---|---|
| `gto_d2_kit` | every source starts with `#pragma GCC optimize("O0")`, plus global `-ffast-math` | `d2-production`: `-O0 -ffast-math` |
| `gto_d1_kit` | Release (`-O3`) plus global `-ffast-math`, no pragmas | `d1-production`: `-O3 -ffast-math` |
| — | reference point without fast-math | `O2` |

The `O0` pragma in d2 is most likely there because of compile time and memory. For `pppp_AA`
(700 KB), the original takes 32 s and 0.7 GB to compile at `-O2`, and the optimized version takes
16 s and 0.35 GB.

## Results (2026-12-16, i7-7700HQ, g++ 13.3)

| Input | ops `*` / `/` / `pow` ref → opt | d2-production | O2 | d1-production |
|---|---|---|---|---|
| `d2_ee_ppps_AA` (optimized set) | 6884/679/119 → 4012/9/18 | **3.3×** | 2.7× | 1.4× |
| `d2_ee_pppp_AA` (optimized set) | 17289/1363/167 → 10190/12/20 | **2.9×** | 2.7× | 1.5–2× |
| `d_kinetic5` | 400/113/7 → 415/4/6 | 1.2× | 1.5× | **0.95×** |
| `d_ne_pp_A0` | 215/98/7 → 304/3/4 | 1.5× | 1.6× | **1.07×** |
| `d_overlap5` | 160/29/2 → 164/3/2 | 1.1× | 1.3× | **1.09×** |
| `d_ee_ppps_A4` (niedoida's stages glued into one function, see below) | 626/459/3 → 928/8/2 | 1.5× | 1.8× | 1.5× |

The bold column is the configuration niedoida actually uses for that file. All runs: 0 failures.

`d_ee_ppps_A4` is the current niedoida d1 two-electron gradient, but with the stages glued into one function.
niedoida splits it into separate functions, each in its own file (`_ints` → `_vr` → `_et` → `_hr`, plus a driver;
see CLAUDE.md, "Input data"). The reference here is therefore the glued function, not niedoida's split build,
where the compiler cannot optimize across stages and the intermediate arrays go through memory.

Conclusions:

- **d2 Hessians: about 3× faster** in the real build configuration.
- **d1 gradients (kinetic, ne, overlap): no gain** at `-O3 -ffast-math`. The compiler already does
  the equivalent work on such small functions. The optimizer also *increases* the number of
  multiplications there while removing divisions.

## d1 two-electron gradients (`testData/d1_ee`, 2026-12-18)

These are niedoida's current `d_ee` gradients with the stages glued into one function (see the note above
and CLAUDE.md, "Input data"). The reference is the glued function, so the comparison ignores the split
build. One `*_A4` file (gradient with respect to center A) per shell combination; µs per call for the
optimized function, same session:

| File | KB | `*` / `/` / `sqrt` ref → opt | `-O0 -ffast-math` | `-O2` | **`-O3 -ffast-math`** topo | **`-O3 -ffast-math`** DFS |
|---|---|---|---|---|---|---|
| `psss` | 5 | 92/48/2 → 128/5/1 | 1.63× | 1.42× | 1.11× | 1.13× |
| `ppss` | 11 | 217/134/2 → 294/7/1 | 1.81× | 1.75× | 1.34× | 1.35× |
| `ppps` | 30 | 626/459/2 → 929/8/1 | 1.62× | 1.82× | 1.53× | 1.51× |
| `pppp` | 93 | 1908/1323/2 → 2906/8/1 | 1.60× | 1.77× | 1.05× | 1.07×¹ |
| `dpps` | 59 | 1332/920/137 → 2021/8/3 | 1.62× | 1.65× | 1.59× | 1.59× |
| `dppp` | 187 | 4014/2443/407 → 5988/8/3 | 1.49× | 1.39× | 1.01× | 1.11× |
| `ddps` | 156 | 3366/2443/497 → 5320/8/7 | 1.51× | 1.65× | 1.04× | 1.07× |
| `ddpp` | 433 | 9268/4343/1487 → 12794/8/7 | 1.27× | 1.25× | 0.98× | 1.05× |
| `ddds` | 345 | 7363/4343/1457 → 10786/8/13 | 1.41× | 1.35× | 1.07× | 1.11× |
| `dddp` | 923 | 19441/9189/4367 → 26711/8/13 | 1.21× | 1.19× | 0.95× | 1.03× |

¹ The DFS run measured a slower reference for `pppp` (1.215 vs 1.065 µs, same code), so its 1.22× speedup is
drift. The value here uses the optimized time alone (2% faster than topo).

- **At niedoida's d1 flags (`-O3 -ffast-math`) there is no gain on medium and large files**: 0.95–1.07×
  (topological), 1.03–1.11× (DFS). The small `ppss`/`ppps`/`dpps` gain 1.3–1.6×, a fraction of a µs.
  As with the one-electron gradients, hessopt removes almost all `/` and `sqrt` but adds 40–55% `*`, and at
  `-O3` the compiler already does most of that work on this (Obara–Saika-like) code.
- DFS order: 3–6% faster at `-O3` on the larger files, 20–40% slower at `-O0`.
- `dddd` (2.2 MB) was not measured (compile time).

**Open: numerical differences.** On `dppp`, `ddds` and `dddp`, single outputs at a few points differ from
the reference by a relative 1e-8 to 1.5e-6 (`dppp` 1, `ddds` 1, `dddp` 20–29 of 1.15 M values), above the
benchmark threshold. Everywhere else the maximum is 1e-10–1e-9. It also happens at plain `-O2`, so it is
not fast-math. It is **not** a fingerprint collision: with `--canonical-keys expanded` the generated code for
`dppp` and `ddds` is byte-identical (`dddp` with expanded keys needs >10 GB and was not run). So it comes
from the rearrangement itself (reordering, CSE, division by multiplying with a reciprocal, polynomial
normalization: likely cancellation). Not yet known which side is more accurate; next step: evaluate both in
`__float128` at the failing points. Until then, treat hessopt output for larger d1_ee functions as not
validated.

## Effect of parsing `std::pow(x, 2)` as `x*x` (`GraphParser.max_expanded_power`)

Since this change, `std::pow(x, n)` with an integer literal 2 ≤ n ≤ `max_expanded_power` (default 2) is
parsed as a product. It then takes part in canonical forms, so `(xA-xB)^2` and `(xB-xA)^2` become the
same node, and the generated code needs no `pow` call. A/B on `d2_ee_pppp_AA`, same session
(`--max-expanded-power 0` vs `2`; µs per call, 0 failures):

| | `-O0 -ffast-math` | `-O2` | `-O3 -ffast-math` | `*` | `pow` | parse + optimize |
|---|---|---|---|---|---|---|
| `pow` as an atom | 5.98 | 4.61 | 4.39 | 10190 | 20 | 24 s |
| `x^2` as a product | **5.06** | **4.38** | **3.71** | 9344 | 7 | 80 s |

The run time improves by 5–15% at every flag set; the optimizer takes about 3× longer, because the
squares expand into larger canonical polynomials. The result tables in the other sections were
measured before this change. Note that absolute times drift between sessions on this machine (up to
~25%), so compare variants only within one run.

## Comparison with `sympy.cse` (`compare_sympy.py`)

`compare_sympy.py` puts hessopt next to a generic baseline. Each function body is turned into SymPy
expressions (definitions substituted, not expanded). `sympy.cse` then runs over all outputs at once,
and C code is generated with small integer powers expanded into multiplications. Requires
`pip install -e ".[compare]"`.

Results (2026-12-16, same machine; times are µs per call; 0 failures for both everywhere, max relative
error ≤ 6e-10):

| Input | Flags | Original | **hessopt** | sympy.cse |
|---|---|---|---|---|
| `d2_ee_ppps_AA` | `-O0 -ffast-math` | 7.3 | **2.25** | 2.94 |
| | `-O2` | 4.8 | **1.75** | 2.30 |
| | `-O3 -ffast-math` | 2.18 | **1.50** | 2.3 |
| `d2_ee_pppp_AA` | `-O0 -ffast-math` | 17.2 | **5.81** | 7.72 |
| | `-O2` | 9.7 | **4.59** | 6.33 |
| | `-O3 -ffast-math` | 7.3 | **4.40** | 6.72 |

| `d2_ee_pppp_AA` | `*` | `/` | compile `-O3 -ffast-math` |
|---|---|---|---|
| original | 17279 | 1363 | 41 s |
| hessopt | **10180** | **12** | **19 s** |
| sympy.cse | 15651 | 36 | 42 s |

What this shows:

- **On the two larger files, hessopt is 1.3–1.5× faster than `sympy.cse`.** At `-O3 -ffast-math`, `sympy.cse` adds nothing over
  the compiler alone, while hessopt still gives 1.45–1.65×.
- **The difference is mostly in multiplications.** `sympy.cse` only matches identical subtrees; it does
  not normalize polynomials, so it misses equal polynomials written differently. It removes divisions
  well too (`x/y` becomes `x*y**-1`).
- **hessopt output compiles about 2× faster;** the `sympy.cse` output compiles as slowly as the original.

**Small functions are a different story** (µs per call; the faster of hessopt and sympy.cse in bold):

| Input | `-O0 -ffast-math` orig / hessopt / sympy | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|
| `d2_ee_ssss_AA` (5 KB) | 1.04 / 0.49 / **0.25** | 0.16 / 0.11 / **0.09** | 0.10 / 0.10 / **0.09** |
| `d2_ee_psss_AA` (18 KB) | 3.20 / 0.65 / **0.44** | 0.90 / 0.24 / 0.24 | 0.21 / **0.19** / 0.21 |
| `d2_ee_psss_AC` (18 KB) | 1.88 / 0.69 / **0.36** | 0.96 / 0.25 / 0.25 | 0.20 / 0.25 / 0.24 |
| `d2_ee_ppss_AC` (66 KB) | 3.29 / 1.19 / **1.04** | 1.95 / **0.73** / 0.74 | 0.82 / **0.67** / 0.75 |

On these, `sympy.cse` wins at `-O0` and the two tie at `-O2`/`-O3`. A likely cause (unverified):
hessopt keeps ~15 `std::pow` calls, which are real libm calls at `-O0`, while the SymPy code generator
expands small integer powers into multiplications. hessopt's advantage appears only on the larger
functions (≥ ~200 KB), where polynomial normalization finds much more sharing.

Caveat: `sympy.cse` is the weak baseline. The strong one for this kind of expression is FORM's
`Optimize` (Horner schemes + CSE with Monte Carlo tree search), which has not been compared yet.

## Comparison with FORM `#optimize` (`compare_form.py`)

[FORM](https://github.com/vermaseren/form)'s code optimizer (multivariate Horner schemes + CSE;
`O3` = Monte Carlo tree search, `O4` = stochastic local search) is the tool physicists use for huge
expressions. FORM is not a Python dependency: download a release binary and pass `--form PATH`.

How the input is handed to FORM is described in the script's docstring. In short:
- FORM gets the same frozen variables as hessopt.
- exp/sqrt/division become atoms, whose arguments are optimized level by level.
- All outputs are optimized jointly with bracket markers.
- **FORM expands every polynomial it is given**, which is how it works.

Results (2026-12-17, FORM 5.0.2; times are µs per call, fastest optimized variant in bold, 0 failures
everywhere):

`d2_ee_ppss_AC` (66 KB), generation time hessopt 0.8 s, FORM O1 0.7 s, O2 127 s, O4 232 s
(O3 took 284 s in a development run and produced the worst code of O2–O4):

| variant | `*` | `+` | `-` | `-O0 -ffast-math` | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|---|---|---|
| original | 2409 | 795 | 326 | 3.28 | 2.08 | 0.73 |
| **hessopt** | 1903 | 696 | 185 | **1.35** | **0.75** | **0.68** |
| FORM O1 | 5097 | 3395 | 14 | 4.41 | 2.01 | 1.85 |
| FORM O2 | 2003 | 1069 | 1163 | 2.34 | 1.12 | 0.99 |
| FORM O4 | **1737** | 973 | 799 | 2.11 | 0.91 | 0.88 |

`d2_ee_ppps_AA` (213 KB), FORM O1 only (O2 would take an estimated ~12 h, see below):

| variant | `*` | `-O0 -ffast-math` | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|---|
| original | 6884 | 6.92 | 4.45 | 1.97 |
| **hessopt** | 4002 | **2.24** | **1.69** | **1.46** |
| FORM O1 | 21692 | 19.2 | 8.78 | 7.98 |

What this shows:

- **hessopt beats FORM on medium and large functions at every flag set**, and on `ppss_AC` even
  `sympy.cse` beats FORM. The best FORM level (O4) finds *fewer* multiplications than hessopt, but
  about twice as many additions and subtractions, and it runs 1.2–1.6× slower.
- **The cause is expansion.** The automateusz output is a compact, partly factored expression tree.
  FORM expands it into monomials and rebuilds structure with a Horner scheme, which recovers only part
  of it. `sympy.cse` keeps the tree and only extracts repeats. hessopt expands only to compare forms
  (canonical keys) and emits code from the compact structure.
- **FORM doesn't scale on these inputs.** The greedy step of O2–O4 grows roughly cubically with
  the size of the expression: 0.4 s at 16 KB of FORM input, 146 s at 110 KB, and an estimated ~12 h
  at 732 KB (`ppps_AA`). O1 is fast, but its code is worse than the original.
- **On small functions (≤ 18 KB) FORM O2 is competitive** and often the fastest, e.g. `ssss_AA` at
  `-O0`: 0.19 µs vs hessopt 0.49 µs.
- Not tried: a setup that keeps every intermediate variable as a symbol (no expansion), which might
  suit FORM better. This is "FORM used reasonably", not "FORM tuned by an expert".
