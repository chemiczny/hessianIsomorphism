# Hessian benchmark against libint

The full set of second derivatives (all 78 components over the 12 center coordinates) of the
electron-repulsion integrals for one **primitive quartet**, `(pp|ss)`, `(pp|ps)`, `(pp|pp)` or `(ds|ss)`, is computed three ways:

1. **automateusz** (as in niedoida's `gto_d2_kit`): the generated block functions `AA`, `AB`, `AC`
   plus the hand-written permutation blocks from
   [automateusz_gto_d2](https://github.com/chemiczny/automateusz_gto_d2), and the Boys function
   values (`F_0..F_4` for `(pp|ss)`, `F_0..F_5` for `(pp|ps)`, `F_0..F_6` for `(pp|pp)`);
2. **hessopt**: the same, with the generated functions optimized by hessopt, either one function per
   block or all six independent blocks merged into **one graph**, each in the default or DFS statement order;
3. **libint 2** `Engine(Operator::coulomb, deriv_order = 2)`.

## Running

```bash
# 1. inputs: testData/inputs_d2_ee_optimized.tar.xz extracted (see CLAUDE.md)
# 2. automateusz sources with the permutation blocks
git clone https://github.com/chemiczny/automateusz_gto_d2.git /path/to/automateusz_gto_d2
# 3. libint (the "full" build has second-derivative ERIs) + headers
conda create -n libint_bench -c conda-forge --override-channels \
    "libint=2.14.1=full*" libint-devel libint-cxx-devel eigen boost-cpp
# 4. generate, build, verify, time (~15-20 min, mostly compiling the merged function at -O2/-O3)
benchmarks/libint/run.sh ppps /path/to/automateusz_gto_d2 ~/miniconda3/envs/libint_bench
# (pp|pp): the merged function has ~33k statements (hessopt) / ~85k (original), which takes 7-8 min and
# 6-7.5 GB per -O2/-O3 compile (hessopt) or more than the RAM (original); build it at -O0 only (~13 min)
MERGED_SETS=O0fm benchmarks/libint/run.sh pppp /path/to/automateusz_gto_d2 ~/miniconda3/envs/libint_bench
```

Files:

| File | Purpose |
|---|---|
| `quartets.py` | The supported quartets: which generated functions and permutation blocks the 10 Hessian blocks need, and the 6 calls of the merged variant. |
| `generate.py` | Copies the generated functions and the 7 permutation blocks; writes the hessopt versions (default and DFS statement order), the merged function and its hessopt versions, and `quartet.hpp` (sizes, block functions, element remaps). |
| `build_merged.py` | Merges the 6 independent blocks into one C++ function (see below). |
| `common.hpp` | Quartet, Boys values via libint's `FmEval_Chebyshev7`, the 10-block and 6-block + invariance Hessians, libint setup. |
| `check.cpp` | Establishes the conventions against libint (see Verification). |
| `bench.cpp`, `bench_merged.cpp` | Verification against libint for 1024 random quartets, then timing (median of 7). |
| `boys_cost.cpp` | Cost of the Boys function alone. |

## How the two sides are matched

- **Conventions** (`check.cpp`): automateusz uses *unnormalized* primitives. With every automateusz
  value divided by libint's primitive normalization `∏ N(α, l)`, all 2430 values (10 blocks × 9
  components × 27 elements) agree. `N = (2α/π)^{3/4} (4α)^{l/2}` for l ≤ 1. Element order
  (a, b, c, d row-major) and derivative layout (`d2eexy` of block `XY` = ∂/∂X_x ∂/∂Y_y) are the same as
  in libint.
- **Boys function**: computed once per quartet (libint's Chebyshev interpolation) and shared by all
  blocks. It costs 0.05 µs, which is negligible.
- **Translational invariance**: libint exploits it. For a fair comparison, the "6 blocks" variants
  compute only `AA AB AC BB BC CC` and get the D blocks from
  `AD = −(AA+AB+AC)`, `BD = −(ABᵀ+BB+BC)`, `CD = −(ACᵀ+BCᵀ+CC)`, `DD = −(AD+BD+CD)`
  (ᵀ = swap of the two center-coordinate indices).
- **Merged graph** (`build_merged.py`): the six block calls are inlined into one function. Parameters
  are replaced by the (permuted) actual inputs and locals get a per-block suffix. The frozen variables
  of each center order are matched numerically to those of the `ABCD` order: an equal one becomes the
  shared `ABCD` variable (`p, q, P, Q` are invariant under A↔B and swap under bra↔ket), an opposite one
  (`xAB` under A↔B) an ordinary local `-xAB` that hessopt canonicalizes. hessopt then optimizes the whole
  function as one graph.
- **Verification**: every variant is compared with libint on all 78 components × all elements for 1024
  random quartets (`(pp|ps)`: 2 488 320 values, `(pp|pp)`: 7 464 960) before it is timed. For `(pp|ps)`,
  everywhere, including the original automateusz code, the same 2 near-zero values differ by a relative
  ~7e-8. For `(pp|pp)` 22 values of the original automateusz code differ by up to 5e-7, and 24–26 of
  hessopt's. These are precision differences of the generated code, not errors.

## libint configuration used

| | |
|---|---|
| Package | conda-forge `libint-2.14.1-full_h28c1ba3_100` (+ `libint-devel`, `libint-cxx-devel`) |
| Source | pre-generated `libint-2.14.1-7-6-4-7-7-6_mm10f12ob2_0.tgz` (sha256 `e2ebd1359a9a…`) |
| ERI max angular momentum for derivative order 0 / 1 / 2 | 7 / 6 / 4 |
| `LIBINT_OPT_AM` | 4 |
| `LIBINT_ENABLE_UNROLLING` | 100 |
| Contracted integrals in generated code | yes (`LIBINT_CONTRACTED_INTS`) |
| Vectorization | `LIBINT2_REALTYPE double`, vector method `block`: no SIMD, no FMA generation |
| Compiler / build | conda-forge GCC 15.3.0, `CMAKE_BUILD_TYPE=Release`, `ENABLE_XHOST=OFF` |
| Binary | 0 AVX (`ymm`) and 0 FMA instructions; 19 M scalar vs 1.8 M packed SSE2 instructions |

This is a general-purpose x86-64 build. A libint generated for exactly these integrals and compiled
with `-march=native` (AVX/FMA) could be noticeably faster.

## Results

Primitive `(pp|ps)` quartet, full Hessian (78 components × 27 elements), µs per quartet; median of
4 runs (one full `run.sh` + 3 repeats of the same binaries) on an i7-7700HQ. Single runs on this machine
occasionally spike by 2–3×, which is why medians are used. Every variant passed the verification
(2 488 320 values vs libint) before timing. hessopt here includes `std::pow(x, 2)` → `x*x` (#8).
"DFS" = the same hessopt graph, statements emitted in DFS order (`GraphParser.emit_order`, see below).

| Variant | `-O0 -ffast-math` (niedoida d2) | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|
| automateusz, 10 blocks (as in niedoida) | 96.2 | 51.8 | 27.6 |
| automateusz, 6 blocks + invariance | 53.9 | 31.3 | 16.4 |
| automateusz, 6 blocks merged into one function | 54.5 | 32.7 | 17.2 |
| hessopt, 6 blocks + invariance | 16.6 | 14.3 | 12.8 |
| hessopt DFS, 6 blocks + invariance | 20.8 | 13.3 | 12.3 |
| hessopt, 6 blocks as one graph | **15.8** | 13.5 | 13.1 |
| **hessopt DFS, 6 blocks as one graph** | 18.9 | **12.0** | **11.5** |
| **libint 2.14.1** (prebuilt) | | **11.3** | |

- **Best hessopt vs libint: 11.5 vs 11.3 µs, i.e. on par** in this case (DFS order, one graph,
  `-O3 -ffast-math`). Before DFS order the best was 13.1 µs (~1.15× slower than libint).
- **Against niedoida's current setup** (10 blocks, `O0` pragma, 96 µs), hessopt as one graph at the same
  flags is 6.1× faster, and libint is 8.5× faster.
- **What one graph gives:** the six blocks share the Gaussian prefactors (`exp` calls 36 → 6, the
  minimum; 9 before #8). Multiplications drop from 29.1k to 23.5k. The run-time gain is clear at `-O0`
  and, with DFS order, at `-O2`/`-O3`. Compiling the merged hessopt function takes ~2 min at `-O2` versus 2 s at `-O0`.
- **Boys function:** 0.05 µs per quartet; irrelevant for the comparison.

### `(pp|pp)` (2026-12-18)

Same method, 81 elements per component; median of 4 runs. The merged variants were built at `-O0` by
`run.sh` (`MERGED_SETS=O0fm`), and hessopt DFS as one graph separately at `-O2` (compile 8 min, 5.7 GB) and
`-O3 -ffast-math` (7 min, 7.5 GB); the original merged function was not compiled at `-O2`/`-O3` (85k
statements). Every variant passed the verification (7 464 960 values vs libint, see above) before timing.

| Variant | `-O0 -ffast-math` (niedoida d2) | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|
| automateusz, 10 blocks (as in niedoida) | 177.6 | 104.1 | 76.8 |
| automateusz, 6 blocks + invariance | 106.1 | 64.2 | 48.1 |
| automateusz, 6 blocks merged into one function | 125.9 | | |
| hessopt, 6 blocks + invariance | **46.2** | 37.3 | 35.7 |
| hessopt DFS, 6 blocks + invariance | 52.5 | 35.4 | 33.5 |
| hessopt, 6 blocks as one graph | 48.6 | | |
| **hessopt DFS, 6 blocks as one graph** | 54.6 | **35.0** | **32.9** |
| **libint 2.14.1** (prebuilt) | | **19.6** | |

Operations (generated `AA`+`AB`+`AC`): `*` 56 456 → 39 185, `/` 6005 → 39, `pow` 494 → 21. Merged function:
`*` 111 270 → 67 256, `exp` 36 → 6.

- **libint is 1.7× faster than the best hessopt** (19.6 vs 32.9 µs), while for `(pp|ps)` they were on par.
  From `(pp|ps)` to `(pp|pp)` (27 → 81 elements) libint gets 1.7× slower, hessopt 2.9× slower and the
  original code 2.8× slower (`-O3 -ffast-math`, 10 blocks). As with the gradients
  (`benchmarks/libint_gradient/`), libint's advantage grows with the angular momentum.
- **Against niedoida's current setup** (10 blocks, `O0` pragma, 177.6 µs): hessopt at the same flags is
  3.8× faster, libint 9× faster.
- **One graph no longer helps**: within noise of the per-block DFS variant at `-O2`/`-O3`, and slower at
  `-O0`. The copies called with permuted centers share little beyond the prefactors, while the compile
  takes minutes and gigabytes instead of seconds.
- **Hessian vs gradient code** (`(pp|pp)`, `-O3 -ffast-math`, niedoida's code as built): Hessian 76.8 µs,
  gradient 6.56 µs (`benchmarks/libint_gradient/`), i.e. 11.7× for 6.5× more components; libint 8×. Per
  component the McMurchie–Davidson Hessian code costs ~1.8× the d1 gradient code, as for `(pp|ps)`.
- **With `GraphParser.reciprocal_keys`** (2026-12-21, see CLAUDE.md): the generated `AA`+`AB`+`AC` go from
  63 239 to 37 036 operations (−41%; `*` 39 215 → 22 300). Two `MERGED_SETS=none` builds, old and new binaries
  run back to back, median of 3 (µs): libint 20.5 / 20.4, niedoida as built (10 blocks, `-O0`) 179 / 180 (controls);
  hessopt 6 blocks `-O0` 46.4 → 31.7, DFS `-O2` 36.0 → 24.3, `-O3` 37.3 → 26.2, DFS `-O3` 35.1 → **23.1**.
  **libint is now only 1.13× faster** (20.4 vs 23.1 µs, before 1.7×), and against niedoida as built hessopt is
  5.7× faster at the same flags (before 3.9×). All variants passed the verification (the same 22–26 known
  precision differences as before). The merged function was not built.

`(pp|pp)` with `reciprocal_keys` (2026-12-21): the full `run.sh pppp` table of that build (`MERGED_SETS=none`,
single run; the back-to-back medians above are the fair comparison with the default):

| Variant | `-O0 -ffast-math` (niedoida d2) | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|
| automateusz, 10 blocks (as in niedoida) | 187.7 | 108.5 | 83.1 |
| automateusz, 6 blocks + invariance | 113.0 | 66.3 | 51.1 |
| hessopt, 6 blocks + invariance | **31.8** | 26.8 | 24.3 |
| **hessopt DFS, 6 blocks + invariance** | 39.5 | **24.8** | **22.8** |
| **libint 2.14.1** (prebuilt) | | **19.8 / 20.5** | |

### `(pp|ss)` (2026-12-20)

Same method, 9 elements per component; single `run.sh ppss` run. Every variant passed the verification (829 440
values vs libint). The `CC` block calls `sspp_AA` with the centers in CDAB order.

| Variant | `-O0 -ffast-math` (niedoida d2) | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|
| automateusz, 10 blocks (as in niedoida) | 37.5 | 18.9 | 6.84 |
| automateusz, 6 blocks + invariance | 21.6 | 11.9 | 4.49 |
| automateusz, 6 blocks merged into one function | 21.9 | 12.7 | 4.54 |
| hessopt, 6 blocks + invariance | 5.38 | 4.36 | 3.98 |
| hessopt DFS, 6 blocks + invariance | 7.02 | 4.20 | 3.61 |
| hessopt, 6 blocks as one graph | **4.18** | 3.85 | 3.48 |
| **hessopt DFS, 6 blocks as one graph** | 5.49 | **3.25** | **3.08** |
| **libint 2.14.1** (prebuilt) | | **5.13 / 5.28** | |

- **hessopt is 1.7× faster than libint** (3.08 vs 5.1–5.3 µs), and one graph helps here (merged function: 5974
  statements, compiles in seconds).
- **With `GraphParser.reciprocal_keys`** (1/x keyed by the inverse of key(x), see CLAUDE.md) the merged
  function goes from 11 254 to 8 055 operations (`*` 7336 → 5200). Old and new binaries run back to back,
  median of 3 (µs): libint 5.17 / 5.16, one graph `-O0` 4.27 → 3.39, 6 blocks DFS `-O3` 3.74 → 3.04, one graph
  DFS `-O2` 3.39 → 2.73, one graph DFS `-O3` 3.01 → **2.48**, i.e. **2.1× faster than libint**. All variants
  again passed the verification against libint.

### `(ds|ss)` (2026-12-21)

The first quartet with a `d` shell. **automateusz emits `d` as 5 real solid harmonics** (xy, yz, z², xz, x²−y²,
`yacas_scripts/cartesian_to_spherical.ys`; outputs indexed 0–4), while `s` and `p` stay cartesian. So libint
gets a *pure* shell for l ≥ 2, the order is libint's standard pure order, and the normalization is the same
`∏ N(α, l)` with `N = (2α/π)^{3/4} (4α)^{l/2} / sqrt((2l−1)!!)` (`check.cpp`: one constant ratio on all 450
values). Only `dsss_AA` is generated with A as the d center; AB, AC and BC are computed by `sdss_AB`,
`ssds_AC` and `sssd_AC` with the two centers swapped (BA, CA, CB), so the merged variant transposes those
copies (`quartets.copy_transposed`). Every variant passed the verification (460 799 values vs libint).

| Variant | `-O0 -ffast-math` (niedoida d2) | `-O2` | `-O3 -ffast-math` |
|---|---|---|---|
| automateusz, 10 blocks (as in niedoida) | 36.6 | 16.6 | 5.74 |
| automateusz, 6 blocks + invariance | 19.4 | 10.3 | 3.75 |
| hessopt, 6 blocks + invariance | 4.24 | 3.54 | 2.97 |
| hessopt, 6 blocks as one graph | **3.33** | 2.82 | 2.47 |
| **hessopt DFS, 6 blocks as one graph** | 4.01 | **2.60** | **2.40** |
| **libint 2.14.1** (prebuilt) | | **6.6 / 7.0** | |

- **hessopt is ~2.8× faster than libint**: with one d shell and three s shells libint's fixed per-call cost
  dominates, as for `(pp|ps)` gradients. Merged function: 22 296 → 9548 operations.
- **`reciprocal_keys` helps less here**: merged function 9548 → 8695 operations (−9%; −6% for the generated
  functions). Back to back, median of 3 (µs): libint 6.41 / 6.38, 6 blocks `-O0` 4.02 → 3.57, 6 blocks DFS `-O3`
  2.90 → 2.71, one graph `-O0` 3.13 → 2.84, one graph DFS `-O2` 2.60 → 2.38, one graph DFS `-O3` 2.25 → **2.19**
  (2.9× faster than libint).

### Resubstitution (2026-12-21)

`CppParser.resubstitution` (see CLAUDE.md) on top of `reciprocal_keys`: `run.sh` with
`GENERATE_ARGS="--reciprocal-keys --resubstitution"`. µs per quartet, median of 3 back-to-back runs, all variants
timed in one session (the last `(pp|pp)` row in a second run right after it, libint 20.7 there):

| Quartet | Variant | `reciprocal_keys` | + resubstitution | libint |
|---|---|---|---|---|
| `(pp\|ss)` | merged, DFS, `-O3` | 2.47 | **2.31** | 5.23 |
| | merged, `-O0` | 3.36 | 3.10 | |
| | 6 blocks, DFS, `-O3` | 2.99 | 2.73 | |
| `(ds\|ss)` | merged, DFS, `-O3` | 2.30 | **2.12** | 6.80 |
| | merged, `-O0` | 2.98 | 2.75 | |
| | 6 blocks, DFS, `-O3` | 2.89 | 2.48 | |
| `(pp\|ps)` | merged, DFS, `-O3` | 7.94 | **6.73** | 11.72 |
| | merged, `-O0` | 10.17 | 9.14 | |
| | 6 blocks, DFS, `-O3` | 8.26 | 7.07 | |
| `(pp\|pp)` | 6 blocks, `-O0` | 32.9 | 31.0 | 21.2 |
| | 6 blocks, DFS, `-O3` | 24.7 | **21.6** | 20.7 |

- Operations of the merged function: `(pp|ss)` −12%, `(ds|ss)` −15%, `(pp|ps)` −17%, `(pp|pp)` −14%. The run time
  follows with −6 to −15%.
- `(pp|ps)` is now 1.7× faster than libint, `(pp|pp)` is 4% slower.
- Agreement with libint is unchanged: no mismatches for `(pp|ss)` and `(ds|ss)`, the same 2 for `(pp|ps)`, and
  24–25 for `(pp|pp)` with and without the pass (max relative difference 5e-7).
- The pair search is quadratic in the graph size: ~3 s per pass for merged `(pp|ss)`, 7 min to generate merged
  `(pp|pp)` (other jobs running).

### Statement order (DFS)

Both orders contain exactly the same statements (same expressions, same operation count); only the line
order differs. The default `networkx` topological order puts almost everything first: in the merged function the
first output update comes at statement ~7900 of ~10 650, so most values stay live until the end. With
`emit_order = "dfs"` every output is preceded by just the inputs it still needs, so values are used soon after
they are computed. Values live at the same time in the merged function (8 bytes each):

| Order | max live | mean live |
|---|---|---|
| topological (default) | 3398 (27 KB) | 2052 |
| DFS | 1987 (16 KB) | 1291 |

About 640 values (shared prefactors, used up to 1215 times) live for more than 5000 statements, so this is
close to what reordering alone can do.

- **`-O2`/`-O3`: 4–12% faster** (most for the merged function). GCC does not reorder a straight-line block this large by itself, so the input
  order decides how much it spills.
- **`-O0`: 20–25% slower**, although the stack footprint is smaller. Our guess (not measured: `perf` is not
  available here): at `-O0` every value goes through the stack, so a dependency costs a store→load round
  trip. DFS places dependent statements next to each other, which leaves the CPU less independent work to overlap,
  while the default order is closer to "level by level".
- **Reusing dead variables** (one `double r[N]` array, slots recycled; hessopt did this in 2019, see
  `rebuild_variable_names`) gave nothing at `-O2`/`-O3` (the compiler allocates registers and stack itself) and
  was slower at `-O0`. It is not implemented.

Why this is the most favourable case for automateusz/hessopt (not measured yet, see `TODO`):

- **One primitive per shell.** libint's fixed per-call overhead weighs the most here. With contracted
  shells (K primitives), libint does part of the work once per contracted quartet, while the
  automateusz approach runs everything K⁴ times.
- **Low angular momentum.** The flat expressions grow much faster with `l` than recursive schemes
  (`dddd` blocks are 24–31 MB of C++). The next step is a quartet with one `d` shell, e.g. `(ss|sd)`.
- **libint was not tuned** for this machine (no AVX/FMA, see above). The automateusz/hessopt code was
  compiled for the same generic x86-64 target (no `-march=native`), so the instruction set is symmetric.

## Where the automateusz code comes from

The generated C++ comes from YACAS scripts in automateusz_gto_d2 (`yacas_scripts/`):
**McMurchie–Davidson with symbolic differentiation**.

- Cartesian Gaussian products are expanded in Hermite Gaussians (`Cart2Herm.ys`, coefficients E).
  The Coulomb integrals are expressed by R_tuv, built recursively from the Boys values
  (`d2R_two_electrons.ys`).
- The second derivative is taken directly with the product rule, d²E·R + dE·dR + dE·dR + E·d²R
  (`hessian_two_electrons_coulomb.ys`). This is done separately for each of the 9 coordinate pairs and
  each Cartesian component, inside nested sums over t, u, v.
- YACAS does a tagged CSE (E, dE, R, dR, d²R pieces collected and substituted). It does not reduce
  divisions, normalize polynomials, or see repeats across derivative cases unless they are literally the
  same tagged expression.
- `#pragma GCC optimize("O0")` is emitted by the generator itself (`emit_eri_d2_divided.ys`), with
  commented-out alternatives such as `no-expensive-optimizations`, which points to compile time as the reason.

So this benchmark is really "naive McMurchie–Davidson + hessopt" against libint's recursion schemes:
hessopt recovers most of the structure that the symbolic differentiation threw away. A generator that
differentiates via the Hermite/Gaussian relations (derivative of an `l` function = combination of
`l+1` and `l−1`, so E and R_tuv are shared by all components and derivatives) would give hessopt much
better input.
