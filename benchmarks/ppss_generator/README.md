# Hand-designed (pp|ss) generator (experiment, 2026-12-21)

How much of the cost comes from the automateusz input, and how much can hessopt recover? Two short scripts
write the merged (pp|ss) functions directly, with the same signatures as the merged automateusz / niedoida ones, so
the existing benchmarks verify and time them.

McMurchie–Davidson in the variables P and R = A − B (K = C − D):

- `d/dA = (a/p) d/dP + d/dR`, `d/dB = d/dP − d/dA`, `d/dC = −(c/q) d/dP + d/dK`
- `d/dP` only raises the index of R_tuv; `d/dR` acts only on the E coefficients. E and R_tuv are shared by all blocks.
- AB and BB cost one subtraction per element once AA and the first derivatives are known; AC and BC three operations.

The Hessian function computes AA AB AC BB BC CC, the gradient function A B C; the D blocks come from translational
invariance in the benchmark. Only (pp|ss), one primitive quartet.

## Results

µs per quartet, median of 3; all variants agree with libint (0 mismatches). Best statement order per flag set.
Different sessions for the two tables.

| Hessian | Operations | `-O0` | best of `-O2`/`-O3` |
|---|---|---|---|
| automateusz merged | 23 609 | | |
| + hessopt (`reciprocal_keys`, resubstitution) | 7049 | 3.01 | 2.26 |
| **this generator** | 3575 | 3.08 | 1.68 |
| + hessopt | 3561 | 1.96 | 1.70 |
| + hessopt with resubstitution | 3238 | 1.95 | 1.65 |
| libint | | | 5.22 |

| Gradient | Operations | `-O0` | `-O3` |
|---|---|---|---|
| niedoida as built (split, 4 centers) | | | 0.84 |
| niedoida, 3 calls as one function | 1588 | 0.84 | 0.47 |
| + hessopt | 1274 | 0.48 | 0.34 |
| + hessopt with resubstitution | 1177 | 0.47 | 0.35 |
| **this generator** | 768 | 0.58 | 0.30 |
| + hessopt | 767 | 0.38 | 0.30 |
| + hessopt with resubstitution | 709 | 0.37 | 0.30 |
| libint | | | 0.90 |

Our times include a fixed overhead (Boys function, copying, D blocks): 0.74 (Hessian), 0.13 (gradient).

The input is the limit, not hessopt: for the Hessian automateusz has 6.6× the operations of this generator, and hessopt
recovers it down to 2×. The gradient input is much better (2×), and most of the gain there comes from merging the
calls and using invariance. Next idea, not tried: generalize to s/p shells and test (pp|pp).

## Running

`REF.cpp` supplies only the function signature.

```bash
# Hessian: REF.cpp = src/merged/merged_orig.cpp written by benchmarks/libint/generate.py --quartet ppss
python benchmarks/ppss_generator/gen_hessian.py REF.cpp hessian.cpp
# gradient: REF.cpp = OUT/src/merged/merged_glued.cpp
python benchmarks/ppss_generator/optimize.py gradient-base NIEDOIDA/gto_d1_kit/src OUT
python benchmarks/ppss_generator/gen_gradient.py OUT/src/merged/merged_glued.cpp gradient.cpp
# hessopt on top, operation counts
python benchmarks/ppss_generator/optimize.py resub hessian.cpp hessian_resub
python benchmarks/ppss_generator/optimize.py count hessian*.cpp
```

To verify and time, compile the result and link it in place of `merged.o` as in `benchmarks/libint/run.sh` or
`benchmarks/libint_gradient/run.sh`, then run the binary with the argument `merged`.
