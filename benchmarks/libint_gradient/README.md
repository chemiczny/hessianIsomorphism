# ERI gradient benchmark against libint

The full first-derivative set (4 centers × 3 components × all elements) of the electron-repulsion integrals
of one **primitive quartet**, `(pp|ps)` or `(pp|pp)`, computed with:

1. **niedoida's `gto_d1_kit` code**: either *split* exactly as niedoida builds it (stage functions `_ints`,
   `_vr`, `_et`, `_hr` and the driver, one file each) or *glued* into one function (`testData/d1_ee`);
2. **hessopt**: the glued functions optimized one by one, or the calls of three centers inlined into one
   function and optimized as **one graph**, each in the default or DFS statement order;
3. **libint 2** `Engine(Operator::coulomb, deriv_order = 1)`.

This is the gradient counterpart of `benchmarks/libint/` (the (pp|ps) Hessian). The same libint build is
used (see the libint configuration there).

## Running

```bash
# 1. inputs: testData/inputs_d1_gradients.tar.xz extracted (see CLAUDE.md)
# 2. a niedoida checkout (the split stage files; dev and master have identical gto_d1_kit sources)
git clone https://github.com/niedoida/niedoida.git /path/to/niedoida
# 3. libint: the same conda env as for benchmarks/libint
# 4. generate, build, verify, time (a few minutes per quartet)
benchmarks/libint_gradient/run.sh ppps /path/to/niedoida/gto_d1_kit/src ~/miniconda3/envs/libint_bench
benchmarks/libint_gradient/run.sh pppp /path/to/niedoida/gto_d1_kit/src ~/miniconda3/envs/libint_bench
```

| File | Purpose |
|---|---|
| `generate.py` | Writes all variants and `quartet.hpp` (sizes, generated functions, how niedoida calls them). `QUARTETS` describes the calls. |
| `bench.cpp` | Verification against libint for 1024 random quartets, then timing (median of 7). Modes `four`, `three`, `merged`, `libint`. |
| `run.sh` | Generate, compile every variant at three flag sets, run. |

## How niedoida computes a gradient

For every center niedoida calls one generated function with the centers in some order and scatters its
elements to the ABCD order (`gto_d1_kit/src/d_ee_<shells>_{A,B,C,D}*`, `two_electrons_gradient_*`):

| Quartet | A | B | C | D |
|---|---|---|---|---|
| `(pp\|ps)` | `eri_gradient_1110_1` (ABCD) | `_1` (BACD) | `_3` (ABCD) | `_4` (ABCD) |
| `(pp\|pp)` | `eri_gradient_1111_1` (ABCD) | `_1` (BACD) | `_1` (CDAB) | `_1` (DCAB) |

niedoida computes **all four centers** (`os1_two_electron_gradient_engine.cpp` calls centers 0..3), while
libint uses translational invariance. So there are two baselines: "4 centers" (as niedoida) and
"3 + invariance" (B for `(pp|ps)`, D for `(pp|pp)` taken as minus the sum of the other three).

**One graph:** the three calls are inlined into one function. A copy called with another center order has
its own `p, q, xP, xAB, ...`. `generate.py` matches each of them numerically against those of the ABCD
order: an equal one becomes the shared ABCD atom (e.g. `p` of the CDAB copy is `q`), an opposite one an
ordinary local `-xAB` that hessopt canonicalizes.

**Conventions:** all values are compared after dividing libint's by the primitive normalization
`∏ N(α, l)`, `N = (2α/π)^{3/4} (4α)^{l/2}`. libint's shell set `3·center + component` matches
`g{x,y,z}` of that center, element order `a, b, c, d` row-major. With these, the glued niedoida code agrees
with libint on the first try.

## Results (2026-12-18, i7-7700HQ, g++ 13.3)

µs per quartet for the whole gradient; median of 4 runs (one `run.sh` + 3 repeats of the same binaries).
Every variant was checked against libint first (`(pp|ps)`: 331 776 values, `(pp|pp)`: 995 328 values).
The bold `-O3 -ffast-math` column is niedoida's flag set for `gto_d1_kit`.

### `(pp|ps)`

| Variant | `-O0 -ffast-math` | `-O2` | **`-O3 -ffast-math`** |
|---|---|---|---|
| niedoida split, 4 centers (**as built**) | 3.83 | 2.81 | **2.03** |
| niedoida split, 3 + invariance | 2.91 | 2.15 | 1.56 |
| niedoida glued, 4 centers | 2.75 | 2.48 | 1.88 |
| niedoida glued, 3 + invariance | 2.10 | 1.90 | 1.41 |
| glued, 3 calls as one function | 2.06 | 1.80 | 1.32 |
| hessopt, 3 + invariance | 1.44 | 1.16 | 1.11 |
| hessopt DFS, 3 + invariance | 1.81 | 1.13 | 0.98 |
| hessopt, 3 calls as one graph | **1.25** | 1.04 | 0.94 |
| **hessopt DFS, 3 calls as one graph** | 1.62 | **1.02** | **0.91** |
| **libint 2.14.1** (prebuilt) | | **1.69** | |

### `(pp|pp)`

| Variant | `-O0 -ffast-math` | `-O2` | **`-O3 -ffast-math`** |
|---|---|---|---|
| niedoida split, 4 centers (**as built**) | 11.09 | 8.32 | **6.56** |
| niedoida split, 3 + invariance | 8.40 | 6.43 | 5.13 |
| niedoida glued, 4 centers | 8.59 | 7.61 | 4.98 |
| niedoida glued, 3 + invariance | 6.58 | 5.89 | 4.00 |
| glued, 3 calls as one function | 6.85 | 5.83 | 3.97 |
| hessopt, 3 + invariance | **4.61** | 4.10 | 3.83 |
| **hessopt DFS, 3 + invariance** | 6.13 | **4.07** | **3.62** |
| hessopt, 3 calls as one graph | 4.84 | 4.28 | 4.04 |
| hessopt DFS, 3 calls as one graph | 6.11 | 4.16 | 3.80 |
| **libint 2.14.1** (prebuilt) | | **2.43** | |

Operation counts for `(pp|pp)`: one glued `eri_gradient_1111_1` has 1908 `*` / 1323 `/`, after hessopt
2902 / 8. The one-graph function (3 calls) goes from 5700 / 3957 to 8534 / 10.

### What this shows

- **Numerically all variants agree with libint.** At most 1 of ~10⁶ values per run is above a relative
  1e-8 (max 1.9e-8). It is the same near-zero value for the original code and for hessopt.
- **`(pp|ps)`: hessopt is 1.85× faster than libint** (0.91 vs 1.69 µs), and 2.2× faster than niedoida as built.
- **`(pp|pp)`: libint is 1.5× faster than the best hessopt** (2.43 vs 3.62 µs) and 2.7× faster than niedoida
  as built. hessopt gains only 1.1× over the glued code at `-O3`, and one graph no longer helps: the
  permuted copies (BACD, CDAB) share little beyond the prefactors.
- **The `(pp|ps)` win is libint's fixed per-call cost, not better code.** Same quartets, libint alone
  (`deriv_order` 0 / 1 / 2): `(pp|ps)` 0.39 / 1.93 / 11.6 µs, `(pp|pp)` 0.45 / 3.07 / 21.3 µs (a
  separate probe; libint timings vary ±20% between runs here). Going from 27 to 81 elements, libint's
  gradient gets ~1.4× slower, the generated code ~4× slower (0.91 → 3.62 µs), since its work is proportional
  to the number of elements. Beyond the smallest quartets libint pulls ahead.
- **Where the time of niedoida's code goes** (`-O3 -ffast-math`): computing 4 centers instead of 3 costs
  1.3×; the split into stages costs 1.1–1.3× over the glued function (the compiler cannot optimize across
  stages, intermediates go through arrays). These two alone, without any hessopt, would give niedoida
  1.4–1.6×.
- **Hessian vs gradient (`(pp|ps)`, `-O3 -ffast-math`, from `benchmarks/libint/`):** libint's Hessian costs
  ~6× its gradient, matching the 78 vs 12 components. niedoida's code: Hessian (10 blocks) 27.6 µs vs gradient
  2.03 µs, i.e. ~14×, so per component the McMurchie–Davidson Hessian code is about 2× more expensive than
  the Obara–Saika-like gradient code. Against libint: original Hessian 2.4× slower, original `(pp|ps)` gradient
  1.2× slower (but 2.7× slower for `(pp|pp)`).
- **`GraphParser.reciprocal_keys` changes nothing here** (2026-12-21, `(pp|pp)`). The hessopt version of
  `eri_gradient_1111_1` is identical in operation count (5150) with and without it; the one-graph function goes
  from 15 206 to 14 910 (−2%). Old and new binaries run back to back, median of 3 (µs): libint 2.46 / 2.49,
  hessopt `-O0` 4.54 / 4.59, hessopt DFS `-O3` 3.69 / 3.57, one graph DFS `-O3` 3.78 / 3.66, i.e. within noise.
  The gradient code divides almost only by `p` and `q` themselves (631× `/ q`, 261× `/ p` in the glued function),
  so there are no unrelated denominator atoms to merge. The Hessian code divides by many separately named
  denominators (`2p`, `4q`, `p·(p+q)`, …), where the option cuts 21–41% of the operations.
