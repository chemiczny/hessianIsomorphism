# Bottom-up code from expanded polynomials: structure and greedy extraction (experiment, 2026-12-22)

Can good code for a Hessian block be found from the expanded output polynomials alone, without knowing the
algorithm that produced them? The test case is the (pp|ss) ERI Hessian (6 blocks, 486 outputs, 258 distinct) of the
hand-designed generator in `benchmarks/ppss_generator`, whose code is the reference: **3003 operations** from the
variables below, about **2570** after hessopt (2653 in hessopt's graph count, which includes the ~85 operations that
compute these variables, so this number is approximate).

In short: no. No output factors, and the outputs are linearly independent. Greedy extraction of common parts from all
outputs at once gets to **4559** operations, **3583** after hessopt, still 1.4× the generator with hessopt. A rule
that prefers parts depending on one group of variables (bra pair, ket pair, Coulomb part) was the only change that
mattered (−33%). Collecting by the Boys values and building output by output are much worse.

## Variables

The generator's recurrences are run on exact sympy expressions (`expand.py`), in independent variables:
α, β, γ, δ (a/p, b/p, c/q, d/q), p, 1/p, q, R = A − B, K = C − D, W = P − Q and F₀…F₄ (the Boys values times the
prefactor and (−2α)^m, as in the generator). β and δ are independent variables here: the 258 distinct outputs (equal
ones merged using β = 1 − α, δ = 1 − γ) have 16–60 terms, 8019 in all. Without merging there are 327 distinct forms;
the factorization and the ranks below are computed on these.

Groups used by the greedy rules: bra pair (α, β, p, 1/p, R), ket pair (γ, δ, q, K), the rest (W, F_m).

## Structure (`structure.py`)

- **Factorization.** Every distinct output (all 327 forms) is a monomial (such as α or γ) times one irreducible polynomial.
  Factorization is unique, so no other way of writing them gives a product of two short polynomials. The reason is
  structural: every output is linear in the F_m, Σ c_m F_m, and a product would need a common factor of all c_m.
- **Separation ranks.** For a split of the variables into two groups, the rank of the coefficient matrix is the least
  number of products f·g (f of one group only):

  | Split | Products per output | Shared factors for all outputs |
  |---|---|---|
  | bra pair (α, β, p, R) \| rest | 3–12, median 6 | 96 \| 155 |
  | geometry and exponents \| W, F_m (Hermite E × R) | 5–12, median 9 | 394 \| 35 |
  | R, K \| rest | 5–16, median 12 | 155 \| 440 |

  35 is exactly the number of Hermite integrals R_tuv with t+u+v ≤ 4: McMurchie–Davidson uses the least possible
  set on that side.
- **Linear independence.** The 258 distinct outputs are linearly independent over the rationals, also with the
  coefficients 1, α, γ, 1/p, αγ. The only relations are the ones already used: equal outputs (symmetry, 486 → 258)
  and the D blocks by translational invariance. That integrals of independent functions are independent follows from
  the Coulomb operator being positive definite; the derivatives were checked by computation.

## Greedy extraction (`greedy.py`)

Fast-extract style: each step takes, over all expressions, the candidate with the largest saving and replaces all its
disjoint occurrences by a new variable; the new definitions can be split further. Candidates: x·y (two variables of
one term), and a divisor g·(b₁ + r·b₂) from every pair of terms of one expression, matched in all expressions with any
cofactor and scale. Cost model: d − 1 multiplications for a term of degree d, one more for a coefficient other than
±1, one addition per term but the first. The best rule adds: a candidate whose variables are all in one group is
"pure", its saving counts twice, and mixed candidates are taken only when no pure one saves anything (`--group-weight 2
--phased --groups 3`). New variables inherit the group.

All counts below are from the same variables, without the final `+=` of the outputs. "+ hessopt" is
`run_hessopt.py` (reciprocal_keys and resubstitution) on the result written as C++ with `be = 1 - al`, `de = 1 - ga`,
`ip = 1 / p` as definitions, minus the 258 `+=` and these 4 definitions; every result agrees with the input at a
random point.

| Variant | Operations | + hessopt |
|---|---|---|
| expanded outputs, nothing shared | 72 810 | |
| greedy, plain rule | 6 754 | 5 645 |
| greedy, pure candidates ×2, 2 groups (bra \| rest) | 4 652 | 3 650 |
| **greedy, pure candidates ×2, 3 groups, mixed ones last** | **4 559** | **3 583** |
| *generator (McMurchie–Davidson)* | *3 003* | *~2 570* |

Rules that did not help:

| Change | Compared with | Operations |
|---|---|---|
| `--kernels`: also all terms of an expression containing one variable, matched as sub-sums | plain / ×2, 2 groups | 6 754 → 6 689 / 4 659 → 4 772 \* |
| weight of pure candidates 1.5, 3 or 5 instead of 2 | ×2, 2 groups (4 659 \*) | 5 501 / 4 704 / 4 713 \* |
| weight 3 instead of 2 | best rule without "mixed ones last" (4 689 \*) | 4 603 \* |
| `--mixed-weight 0.5` instead of a bonus for pure ones | best rule (4 559) | 4 692 |
| `--phases`: groups one after another (b,k,r,m / k,b,r,m / r,b,k,m) | best rule | 4 579 / 4 619 / 4 658 |
| `--score ratio`: saving / (cost of the divisor + 1) | best rule | 4 880 |
| `--score breadth`: saving × number of expressions | best rule | 5 113 |
| `--top-k 3`: random choice among the 3 best (3 seeds) | best rule | 4 569 / 4 622 / 4 624 |
| `--ranked 400` instead of 40 divisors evaluated exactly | plain (6 754) | 6 581 |

\* from an earlier version of `greedy.py` that broke ties differently: it gave 4 659 instead of 4 652 for the
2-group rule; the other rows are from this version.

The random choices land within 1.4% of the greedy one, so there is no clearly better solution nearby: beam search or
backtracking around this greedy is unlikely to pay off. hessopt removes 16–22% more; about 5 points of that come from
knowing β = 1 − α and δ = 1 − γ (best rule with β, δ as independent inputs: 4049 instead of 3845 in the C++ count).

### Other orders of construction

| Variant | Operations |
|---|---|
| collect by F_m (`collect_boys.py`): greedy on the 945 distinct coefficients c_m + assembling Σ λ c_m F_m | 6 268 + 3 393 |
| output by output (`sequential.py`): reuse existing nodes as divisors first, then greedy on the output | 6 964–8 211 |

- **Collecting by F_m** breaks the shared sums of F_m (the R_tuv of McMurchie–Davidson): assembling the outputs from
  their coefficients alone costs more than the whole generator.
- **Output by output** reuses existing nodes 3400–3700 times, but the first outputs choose their intermediates without
  knowing the others, and the result depends a lot on the order (natural 8211, by size 7552 / 7706, reverse 6964).

### Reusing existing nodes

`--recognize` reduces every changed expression with the nodes that already exist before the next candidate is
chosen: a sub-product of a term, or a pair of terms divided by their common monomial, whose value at three random
points (with the identities β = 1 − α, δ = 1 − γ, ip = 1/p, iq = 1/q) is λ times an existing node, a constant or zero.
`--lookahead N` tries the N best candidates and adds `--reuse-weight W` × what recognition saves right after each.
`--scaled` adds candidates c·x (a coefficient times a variable). All on top of the best rule; "+ hessopt" as above.

| Variant | Operations | + hessopt |
|---|---|---|
| best rule | 4 559 | **3 583** |
| `--recognize` (sub-products of degree ≤ 3; ≤ 7 gives the same) | **4 277** | 3 620 |
| `--recognize --scaled` | 4 245 | 4 157 |
| `--scaled` | 5 037 | |
| `--recognize --lookahead 5`, W = 1 / 3 | 4 296 / 4 296 | 3 628 / 3 628 |
| `--recognize --lookahead 20`, W = 1 / 3 | 4 301 / 4 289 | 3 622 / 3 622 |

Recognition replaces ~2100 sub-products and ~1250 pairs, but these are the duplicates that hessopt finds afterwards
anyway (mostly through β = 1 − α and ip = 1/p): it does not lead to a different structure. One step of lookahead sees
only such reuse, which is rare and taken a step later anyway, so it rarely changes the choice. c·x hides the
coefficient multiplications from hessopt's canonical forms. Running hessopt with resubstitution again on its own
output changes nothing (3845 → 3845 in the C++ count): resubstitution only rewires existing nodes and already repeats
its passes until nothing is saved.

Perfect powers: apart from (1 − α)² = β² and (1 − γ)² = δ² there are none, neither as factors of the outputs or of
their F_m coefficients (exact factorization), nor as fragments g·Q² inside the coefficients (every pair of terms A, B
tested for a term ±2√(AB)), nor as intermediate nodes λ·u^k of a sum node u (by value).

## Why the gap

The generator's intermediates (E coefficients, R_tuv) pay off only after several levels of combining, so they are not
frequent parts of the expanded outputs; a greedy step sees only the next saving. The group bonus helps because
parts of one group are exactly such intermediates "in advance". Better code more likely comes from a better
algorithm (spherical functions earlier, centres computed together, choices of recurrences) with hessopt at the end.

## Running

From an empty directory; times on the i7-7700HQ of these runs. Needs sympy (`pip install -e ".[compare]"`).

```bash
G=benchmarks/greedy_extraction     # path from the repo root; scripts use the repo's .venv python
python $G/expand.py .                                               # outputs.json, outputs.pickle (1 min)
python $G/structure.py .                                            # factorization, ranks, independence (3 min)
python $G/greedy.py outputs.json --group-weight 2 --phased --groups 3 --cpp best.ey.cpp   # 4559 (2 min)
python $G/run_hessopt.py best.ey.cpp                                # hessopt on it
python $G/greedy.py outputs.json --group-weight 2 --phased --groups 3 --recognize --max-sub-degree 3  # 4277 (4 min)
python $G/greedy.py outputs.json                                    # plain rule: 6754 (4 min)
python $G/collect_boys.py outputs.json coefficients.json && python $G/greedy.py coefficients.json \
    --group-weight 2 --phased --groups 3                            # 3393 + 6268
python $G/sequential.py outputs.json reverse                        # 6964 (1 min)
```

The scripts print the cost and check every output against the input at a random point mod 2^61 − 1.
