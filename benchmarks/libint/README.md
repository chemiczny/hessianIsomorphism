# Hessian benchmark against libint

The full set of second derivatives (all 78 components over the 12 center coordinates) of the
electron-repulsion integrals for one **primitive (pp|ps) quartet** is computed three ways:

1. **automateusz** (as in niedoida's `gto_d2_kit`): the generated block functions `AA`, `AB`, `AC`
   plus the hand-written permutation blocks from
   [automateusz_gto_d2](https://github.com/chemiczny/automateusz_gto_d2), and the Boys function
   values `F_0..F_5`;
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
benchmarks/libint/run.sh /path/to/automateusz_gto_d2 ~/miniconda3/envs/libint_bench
```

Files:

| File | Purpose |
|---|---|
| `generate.py` | Copies the 7 generated functions and 7 permutation blocks; writes the hessopt versions (default and DFS statement order), the merged function and its hessopt versions. |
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
  of each center order are mapped to the equal ones of the `ABCD` order (`p, q, P, Q` are invariant
  under A↔B, and swap under bra↔ket). hessopt then optimizes the whole function as one graph.
  (hessopt already unified these through their canonical forms; the explicit mapping changes nothing.)
- **Verification**: every variant is compared with libint on all 78 components × 27 elements for 1024
  random quartets (2 488 320 values) before it is timed. Everywhere, including the original automateusz
  code, the same 2 near-zero values differ by a relative ~7e-8. This is a precision difference, not an
  error.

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
