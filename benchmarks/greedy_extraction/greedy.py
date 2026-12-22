"""Greedy extraction of common parts from expanded polynomials, all outputs at once.

Each step takes the candidate with the largest (weighted) saving over all expressions and replaces all its disjoint
occurrences by a new variable, whose definition can be split further in later steps:
- x * y: two variables of one term (also x^2); saving = number of terms - 1;
- a divisor g * (b1 + r * b2) from every pair of terms of one expression (g = their common monomial), matched in all
  expressions with any cofactor and scale; saving = what its occurrences save - the cost of the divisor;
- with --kernels also kernels: all terms of an expression that contain one variable, divided by their common monomial.

A candidate is "pure" if all its variables are in one group (bra pair / ket pair / W and F_m) and "mixed" otherwise;
new variables inherit the group. The best rule found: --group-weight 2 --phased --groups 3.

usage: greedy.py OUTPUTS.json [options]          (see --help)"""
import argparse
import heapq
import random
import time
from collections import defaultdict

from common import (divides, expr_cost, groups, load, mdiv, mmul, normalize, occurrences, replace, saving,
                    term_cost, total_cost, differing, write_cpp)

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("outputs")
parser.add_argument("--kernels", action="store_true", help="also kernels by single variables")
parser.add_argument("--group-weight", type=float, default=1.0, help="factor of the saving of pure candidates")
parser.add_argument("--mixed-weight", type=float, default=1.0, help="factor of the saving of mixed candidates")
parser.add_argument("--groups", type=int, choices=(2, 3), default=2, help="2: bra | rest, 3: bra | ket | rest")
parser.add_argument("--phased", action="store_true", help="mixed candidates only when no pure one saves anything")
parser.add_argument("--phases", default="", help="groups allowed in successive phases, e.g. b,k,r,m")
parser.add_argument("--score", choices=("abs", "ratio", "breadth"), default="abs",
                    help="saving; saving / (cost of the divisor + 1); saving * number of expressions")
parser.add_argument("--top-k", type=int, default=1, help="choose at random among the k best candidates")
parser.add_argument("--seed", type=int, default=0)
parser.add_argument("--ranked", type=int, default=40, help="divisors evaluated exactly in every step")
parser.add_argument("--cpp", help="write the result as a C++ function to this file")
args = parser.parse_args()
t0 = time.time()
rng = random.Random(args.seed)
names, exprs = load(args.outputs)
original = [list(e) for e in exprs]
n_outputs = len(exprs)
group = groups(names, args.groups == 3)
defs, nvar = {}, len(names)
phases = args.phases.split(",") if args.phases else []
phase = 0


def cgroup(vs):
    gs = {group[v] for v in vs}
    return gs.pop() if len(gs) == 1 else "m"


def allowed(g):
    return not phases or g in phases[:phase + 1] or phase >= len(phases) - 1


def score(g, grp, n_expr, dcost):
    base = g if args.score == "abs" else g / (dcost + 1) if args.score == "ratio" else g * n_expr
    return base * (args.group_weight if grp != "m" else args.mixed_weight) - (1e6 if args.phased and grp == "m" else 0)


# candidates of every expression, kept up to date incrementally
cube_count, keys, key_count, key_info, per_expr = defaultdict(int), defaultdict(dict), defaultdict(int), {}, {}
var_exprs = defaultdict(set)


def candidates_of(k):
    e, cubes, ks = exprs[k], defaultdict(int), defaultdict(int)
    for c, m in e:
        vs, ex = [v for v, _ in m], dict(m)
        for a in range(len(vs)):
            if ex[vs[a]] >= 2:
                cubes[(vs[a], vs[a])] += 1
            for b in range(a + 1, len(vs)):
                cubes[(vs[a], vs[b])] += 1
    for i in range(len(e)):
        for j in range(i + 1, len(e)):
            ks[normalize([e[i], e[j]])] += 1
    if args.kernels and len(e) > 2:
        for v in {v for c, m in e for v, _ in m}:
            ts = [(c, m) for c, m in e if dict(m).get(v)]
            if len(ts) > 2:
                ks[normalize(ts)] += 1
    return cubes, ks


def add_expr(k):
    cubes, ks = candidates_of(k)
    per_expr[k] = (cubes, ks)
    for x, n in cubes.items():
        cube_count[x] += n
    for key, n in ks.items():
        keys[key][k] = n
        key_count[key] += n


def remove_expr(k):
    cubes, ks = per_expr.pop(k)
    for x, n in cubes.items():
        cube_count[x] -= n
        if not cube_count[x]:
            del cube_count[x]
    for key, n in ks.items():
        del keys[key][k]
        key_count[key] -= n
        if not keys[key]:
            del keys[key], key_count[key]


def upper_bound(key):
    if key not in key_info:
        key_info[key] = (sum(term_cost(r, m) for m, r in key) + len(key) - 1, expr_cost([(r, m) for m, r in key]))
    a, b = key_info[key]
    return a * key_count[key] - b


def exprs_with(key):
    """expressions that contain all variables of the first term of key"""
    vs = [v for v, _ in key[0][0]]
    if not vs:
        return range(len(exprs))
    s = set(var_exprs[vs[0]])
    for v in vs[1:]:
        s &= var_exprs[v]
    return s


for k in range(len(exprs)):
    add_expr(k)
steps = defaultdict(int)
while True:
    if args.kernels:
        var_exprs.clear()
        for k, e in enumerate(exprs):
            for c, m in e:
                for v, _ in m:
                    var_exprs[v].add(k)
    cands = []
    for (x, y), n in cube_count.items():
        grp = cgroup((x, y))
        if n > 1 and allowed(grp):
            cands.append((score(n - 1, grp, n, 1), "cube", (x, y)))
    for key in heapq.nlargest(args.ranked, key_count, key=upper_bound):
        occ = {k: o for k in (keys[key] if len(key) == 2 else exprs_with(key)) if (o := occurrences(key, exprs[k]))}
        dcost = expr_cost([(r, m) for m, r in key])
        g = sum(saving(exprs[k], o) for k, o in occ.items()) - dcost
        grp = cgroup([u for m, r in key for u, _ in m])
        if g > 0 and allowed(grp):
            cands.append((score(g, grp, len(occ), dcost), "div", (key, occ)))
    if not cands and phases and phase < len(phases) - 1:
        phase += 1
        continue
    if not cands:
        break
    cands.sort(key=lambda c: -c[0])
    _, kind, what = rng.choice(cands[:args.top_k])
    v, nvar = nvar, nvar + 1
    if kind == "cube":
        x, y = what
        defs[v] = ("cube", x, y)
        group[v] = cgroup((x, y))
        xy = ((x, 2),) if x == y else tuple(sorted(((x, 1), (y, 1))))
        for k in [k for k, (cubes, _) in per_expr.items() if (x, y) in cubes]:
            remove_expr(k)
            exprs[k] = [(c, mmul(mdiv(m, xy), ((v, 1),)) if divides(xy, m) else m) for c, m in exprs[k]]
            add_expr(k)
        steps["x*y"] += 1
    else:
        key, occ = what
        exprs.append([(r, m) for m, r in key])
        defs[v] = ("expr", len(exprs) - 1)
        group[v] = cgroup([u for m, r in key for u, _ in m])
        add_expr(len(exprs) - 1)
        for k, o in occ.items():
            remove_expr(k)
            exprs[k] = replace(exprs[k], o, v)
            add_expr(k)
        steps[f"divisor of {min(len(key), 6)}{'+' if len(key) >= 6 else ''} terms"] += 1
    if sum(steps.values()) % 200 == 0:
        print(sum(steps.values()), "steps, cost", total_cost(exprs, defs), f"{time.time() - t0:.0f} s", flush=True)
start = sum(expr_cost(e) for e in original)
print(f"cost {start} -> {total_cost(exprs, defs)} in {sum(steps.values())} steps ({dict(steps)}), "
      f"{time.time() - t0:.0f} s")
print("outputs differing from the input at a random point:",
      differing(names, original, exprs, defs, range(n_outputs)))
if args.cpp:
    write_cpp(args.cpp, names, exprs, defs, range(n_outputs))
