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
Different sessions for the two tables, and the
four last Hessian rows were measured again after the `1/(2p)` change below. The gradient times are older: the row of
the plain generator is from before the change, the two hessopt rows were not timed again.

| Hessian | Operations | `-O0` | best of `-O2`/`-O3` |
|---|---|---|---|
| automateusz merged | 23 609 | | |
| + hessopt (`reciprocal_keys`, resubstitution) | 7049 | 3.01 | 2.26 |
| **this generator** | 3576 | 3.08 | 1.74 |
| + hessopt | 3008 | 2.04 | 1.58 |
| + hessopt with resubstitution | 2653 | 1.81 | 1.52 |
| libint | | | 5.26 |

| Gradient | Operations | `-O0` | `-O3` |
|---|---|---|---|
| niedoida as built (split, 4 centers) | | | 0.84 |
| niedoida, 3 calls as one function | 1588 | 0.84 | 0.47 |
| + hessopt | 1274 | 0.48 | 0.34 |
| + hessopt with resubstitution | 1177 | 0.47 | 0.35 |
| **this generator** | 769 | 0.58 | 0.30 |
| + hessopt | 720 | | |
| + hessopt with resubstitution | 655 | | |
| libint | | | 0.90 |

Our times include a fixed overhead (Boys function, copying, D blocks): 0.74 (Hessian), 0.13 (gradient).

### `1/(2p)` instead of `0.5 * (1/p)`

The first version of the generators wrote 1/(2p) as `0.5 * ip`. hessopt treats a decimal literal as an unknown atom, so
it did not know that 2 · 0.5 = 1 and missed that only 258 of the 405 Hessian outputs are different. With `1 / (2 * p)`
and `reciprocal_keys` it merges them. In one session, hessopt with resubstitution went from 3238 to 2653 operations and
from 1.65 to 1.52 µs (`-O0`: 1.95 to 1.81), so hessopt now does help on top of this generator (1.74 → 1.52 µs); before
it did not clearly. For the gradient: 709 → 655 operations.

### Conclusions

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
