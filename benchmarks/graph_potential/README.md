# Can the graph alone tell how much a better generator would save? (experiment, 2026-12-21)

Roughly, for the Hessians: the graphs hessopt makes from automateusz code look like they have about 2× too many
operations, and for (pp|ss), where a good generator exists, that is what it saves. The saving does **not** come from
replacing nodes by combinations of nodes already in the graph. The good generator computes different intermediates.

**Later the same day:** the good generator used here wrote 1/(2p) as `0.5 * (1/p)`, which hid equal outputs from hessopt.
With `1 / (2 * p)` (see `benchmarks/ppss_generator/README.md`) its Hessian graph has 2527 operations instead of 3080
(bound 35%), so the real saving for (pp|ss) is 62%, not 53%. The tables below were not redone.

## Method

The *private cone* of a node is the node plus every operation used only through it. If the node could be computed
another way, its whole cone would disappear. Cones are the subtrees of the dominator tree towards the outputs.

- **Output cone**: operations that serve a single output.
- **Bound**: the saving if *every* cone could be replaced by 3 operations on existing nodes, e.g. `a*b + c*d`
  (`a*b + c` is 2), for the best choice of disjoint cones. It looks at the shape only and does not check that such a
  replacement exists.

"hessopt" is automateusz code (niedoida code for the gradient), 6 blocks (3 for the gradient) as one function, with
`reciprocal_keys` and resubstitution. "Good generator" is the hand-designed (pp|ss) generator from the branch
`ppss-generator` (`benchmarks/ppss_generator`), parsed by hessopt without resubstitution. Operations are counted in
the graph, without the final `+=`, so they are lower than the counts in the other READMEs.

## Results

| Graph | Operations | Mean output cone | Output cones, share of operations | Bound | Real saving of the good generator |
|---|---|---|---|---|---|
| (pp\|ss) Hessian, hessopt | 6568 | 16.0 | 63% | 60% | **53%** |
| (pp\|ss) Hessian, good generator | 3080 | 3.8 | 50% | 30% | |
| (pp\|ss) gradient, hessopt | 1100 | 4.0 | 27% | 37% | **37%** |
| (pp\|ss) gradient, good generator | 690 | 3.7 | 44% | 31% | |
| (ds\|ss) Hessian, hessopt | 7045 | 14.0 | 41% | 56% | unknown |
| (pp\|ps) Hessian, hessopt | 17 389 | 16.8 | 57% | 58% | unknown |
| (pp\|pp) Hessian, hessopt | 51 310 | 14.6 | 51% | 57% | unknown |

- The good generator has a bound of ~30% too: every output needs a few operations of its own. Read ~30% as the
  background level, not as a saving.
- The other Hessians look like (pp|ss), so a similar gain (~2×) is a reasonable guess for them. It is not measured.

### Do the replacements exist?

`two_op_search.py` looks for nodes equal to one or two operations on existing nodes (`a*b + c`, `a + b - c`, `a*b*c`, …),
outputs included, and applies them greedily. Three operations were not tried.

| (pp\|ss) graph | Before | After | |
|---|---|---|---|
| Hessian, hessopt | 6568 | 6239 | −5.0% |
| Hessian, good generator | 3080 | 2592 | −15.8% |
| gradient, hessopt | 1100 | 1041 | −5.4% |

For the good generator, hessopt's own one-operation resubstitution already gives 2757 (−10%). The outputs keep their
values (checked mod 2^127 − 1), but none of these versions was written out as C++, compiled or timed.

In the hessopt Hessian none of the 861 nodes with the largest cones (14 operations or more) has a replacement that saves
anything; the 5% comes from small cones.

### What the good generator removes

- Of the 6568 Hessian operations, only 300 compute a value (up to sign) that the good generator computes too (gradient:
  136 of 1100). All outputs agree.
- Nodes with several consumers go as well: 97% of them are absent from the good Hessian (gradient: 87%). Being
  isolated does not single out the operations that are redundant.

## Conclusions

- Use the bound and the output cones as a cheap test of whether a function deserves a better generator, not as the basis
  of a new hessopt pass: deeper resubstitution cannot reach the good generator from the automateusz graph.
- A natural check of the prediction is a (pp|ps) generator: it should need roughly 8000 operations instead of 17 389.

## Limits

- Two calibration points only, and the 3 operations of the bound were chosen after seeing the results.
- The output cones miss the gradient completely: 4.0 against 3.7, although 37% can be saved.

## Running

```bash
cd benchmarks/graph_potential
python structure.py --resubstitution FILE.cpp ...       # table 1
python two_op_search.py --resubstitution FILE.cpp       # table 2 (numpy)
python shared_values.py --resubstitution A.cpp GOOD.cpp  # what the good generator removes (mpmath)
```

`FILE.cpp` is `src/merged/merged_orig.cpp` from `benchmarks/libint/generate.py`, or `merged_glued.cpp` for the
gradient. For the good generator leave out `--resubstitution`. The (ds|ss), (pp|ps) and (pp|pp) rows were read from
`merged_hessopt.cpp`, already generated with `--reciprocal-keys --resubstitution`, also without the option.
