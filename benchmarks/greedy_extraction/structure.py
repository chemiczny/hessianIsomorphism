"""Structure of the (pp|ss) Hessian outputs (expand.py): factorization, separation ranks, linear independence.

usage: structure.py OUT_DIR          (reads OUT_DIR/outputs.pickle)

- factorization: every distinct output factored over the rationals (be, de independent);
- separation rank: for a split of the variables into two groups, the rank of the matrix of coefficients
  (monomials of one group x monomials of the other) is the least number of products f * g, f of one group only,
  needed for an output, and for all outputs together (shared f, shared g);
- linear independence of the distinct outputs over the rationals (be = 1 - al, de = 1 - ga), also with coefficients
  1, al, ga, 1/p, al*ga. Ranks are computed mod 2^61 - 1."""
import pickle
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import sympy as sp

data = pickle.load(open(Path(sys.argv[1]) / "outputs.pickle", "rb"))
al, ga, p, q = sp.symbols("al ga p q", positive=True)
be, de, ip = sp.symbols("be de ip")
R, K, W, F = sp.symbols("Rx Ry Rz"), sp.symbols("Kx Ky Kz"), sp.symbols("Wx Wy Wz"), sp.symbols("F0:5")
VARS = [al, be, ga, de, p, q, *R, *K, *W, *F]
PRIME = (1 << 61) - 1


def distinct(outputs):
    seen = {}
    for k, v in sorted(outputs.items()):
        if v != 0:
            seen.setdefault(sp.srepr(v), v)
    return list(seen.values())


def residue(c):
    c = sp.Rational(c)
    return int(c.p) % PRIME * pow(int(c.q), PRIME - 2, PRIME) % PRIME


def rank(rows):
    """rank mod PRIME of sparse rows {column: value}"""
    pivots = {}
    for r in rows:
        r = {c: v % PRIME for c, v in r.items() if v % PRIME}
        while r:
            c = min(r, key=str)
            if c not in pivots:
                pivots[c] = r
                break
            b = pivots[c]
            f = r[c] * pow(b[c], PRIME - 2, PRIME) % PRIME
            for cc, vv in b.items():
                r[cc] = (r.get(cc, 0) - f * vv) % PRIME
                if not r[cc]:
                    del r[cc]
    return len(pivots)


independent = distinct(data["independent"])
polys = [sp.Poly(sp.fraction(sp.together(v))[0], *VARS) for v in independent]
shape = Counter()
for P in polys:
    factors = [f for f, e in sp.factor_list(P.as_expr())[1] if len(sp.Add.make_args(sp.expand(f))) > 1]
    shape[len(factors)] += 1
terms = [len(P.terms()) for P in polys]
print(f"{len(polys)} distinct outputs (be, de independent), {min(terms)}-{max(terms)} terms; "
      f"factors with more than one term per output: {dict(shape)}")
print("degree in F_m:", dict(Counter(max(sum(m[VARS.index(f)] for f in F) for m in P.monoms()) for P in polys)))

splits = {"bra pair (al, be, p, R) | rest": [al, be, p, *R],
          "geometry and exponents | W, F_m": [al, be, ga, de, p, q, *R, *K],
          "R, K | rest": [*R, *K]}
for name, first in splits.items():
    idx = [VARS.index(x) for x in first]
    per, joint, joint_t = [], defaultdict(dict), defaultdict(dict)
    for j, P in enumerate(polys):
        rows = defaultdict(dict)
        for m, c in P.terms():
            a = tuple(m[i] for i in idx)
            b = tuple(e for i, e in enumerate(m) if i not in idx)
            rows[a][b] = residue(c)
            joint[a][(j, b)] = residue(c)
            joint_t[b][(j, a)] = residue(c)
        per.append(rank(rows.values()))
    print(f"{name}: products per output {min(per)}-{max(per)} (median {statistics.median(per)}); "
          f"shared factors for all outputs: {rank(joint.values())} | {rank(joint_t.values())}")

constrained = [sp.expand(v.subs(p, 1 / ip)) for v in distinct(data["constrained"])]


def vector(v):
    d = defaultdict(int)
    for t in sp.Add.make_args(sp.expand(v)):
        c, m = t.as_coeff_Mul()
        d[m] = (d[m] + residue(c)) % PRIME
    return d


for multipliers in ([1], [1, al, ga], [1, al, ga, ip, al * ga]):
    rows = [vector(x * v) for x in multipliers for v in constrained]
    print(f"linear independence with coefficients {multipliers}: rank {rank(rows)} of {len(rows)}")
