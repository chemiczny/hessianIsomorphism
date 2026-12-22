"""Output by output: every output first reuses existing nodes as divisors (any cofactor and scale, matched on their
expansions in the input variables, best saving first), then gets its own greedy extraction (x * y and two-term
divisors, pure candidates weighted, mixed ones only when no pure one saves anything). Its new nodes join the pool.

usage: sequential.py OUTPUTS.json ORDER [GROUP_WEIGHT]     ORDER: natural | reverse | big | small (number of terms)"""
import sys
import time
from collections import defaultdict
from fractions import Fraction

from common import (cgroup_of, divides, expr_cost, groups, load, mdiv, mmul, normalize, occurrences, replace,
                    saving, total_cost, differing)

t0 = time.time()
names, original = load(sys.argv[1])
order_name, weight = sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
group = groups(names)
exprs, defs, nvar = [], {}, len(names)
expansion = {i: {((i, 1),): Fraction(1)} for i in range(len(names))}   # node -> polynomial in the inputs
LIMIT = 4000                                                             # larger expansions are not matched


def pmul(a, b):
    r = defaultdict(Fraction)
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            r[mmul(m1, m2)] += c1 * c2
    r = {m: c for m, c in r.items() if c}
    return r if len(r) <= LIMIT else None


def expand(e):
    total = defaultdict(Fraction)
    for c, m in e:
        p = {(): c}
        for v, k in m:
            for _ in range(k):
                if p is None or expansion.get(v) is None:
                    return None
                p = pmul(p, expansion[v])
        if p is None:
            return None
        for mm, cc in p.items():
            total[mm] += cc
    return {m: c for m, c in total.items() if c}


def mask(terms):
    s = 0
    for m in terms:
        for v, _ in m:
            s |= 1 << v
    return s


pool = []          # (node, key of its expansion, its first coefficient, mask of its variables)


def new_node(kind, a, b=None):
    global nvar
    v, nvar = nvar, nvar + 1
    if kind == "cube":
        defs[v] = ("cube", a, b)
        ok = expansion.get(a) is not None and expansion.get(b) is not None
        expansion[v] = pmul(expansion[a], expansion[b]) if ok else None
        group[v] = cgroup_of(group, (a, b))
    else:
        exprs.append(a)
        defs[v] = ("expr", len(exprs) - 1)
        expansion[v] = expand(a)
        group[v] = cgroup_of(group, [u for c, m in a for u, _ in m])
    if expansion[v]:
        ts = sorted(expansion[v].items())
        pool.append((v, tuple((m, c / ts[0][1]) for m, c in ts), ts[0][1], mask(m for m, c in ts)))
    return v


def best_candidate(mine):
    cands = []
    cubes = defaultdict(int)
    for k in mine:
        for c, m in exprs[k]:
            vs, ex = [v for v, _ in m], dict(m)
            for a in range(len(vs)):
                if ex[vs[a]] >= 2:
                    cubes[(vs[a], vs[a])] += 1
                for b in range(a + 1, len(vs)):
                    cubes[(vs[a], vs[b])] += 1
    for (x, y), n in cubes.items():
        grp = cgroup_of(group, (x, y))
        if n > 1:
            cands.append(((n - 1) * (weight if grp != "m" else 1) - (1e6 if grp == "m" else 0), "cube", (x, y)))
    keys = {normalize([e[i], e[j]]) for e in (exprs[k] for k in mine) for i in range(len(e))
            for j in range(i + 1, len(e))}
    for key in keys:
        occ = {k: o for k in mine if (o := occurrences(key, exprs[k]))}
        g = sum(saving(exprs[k], o) for k, o in occ.items()) - expr_cost([(r, m) for m, r in key])
        grp = cgroup_of(group, [u for m, r in key for u, _ in m])
        if g > 0:
            cands.append((g * (weight if grp != "m" else 1) - (1e6 if grp == "m" else 0), "div", (key, occ)))
    return max(cands, key=lambda c: c[0]) if cands else None


order = list(range(len(original)))
if order_name == "reverse":
    order.reverse()
elif order_name == "big":
    order.sort(key=lambda k: -len(original[k]))
elif order_name == "small":
    order.sort(key=lambda k: len(original[k]))
where, reused = {}, 0
for o in order:
    e = list(original[o])
    while True:                                    # 1. reuse existing nodes
        me, best = mask(m for c, m in e), None
        for v, key, lam0, mk in pool:
            if mk & ~me:
                continue
            occ = occurrences(key, e)
            s = saving(e, occ) if occ else 0
            if s > 0 and (best is None or s > best[0]):
                best = (s, v, occ, lam0)
        if best is None:
            break
        e = replace(e, best[2], best[1], 1 / best[3])
        reused += 1
    exprs.append(e)
    mine = [len(exprs) - 1]
    where[o] = len(exprs) - 1
    while (best := best_candidate(mine)) is not None:    # 2. greedy on this output and its own new nodes
        _, kind, what = best
        if kind == "cube":
            x, y = what
            xy = ((x, 2),) if x == y else tuple(sorted(((x, 1), (y, 1))))
            v = new_node("cube", x, y)
            for k in mine:
                exprs[k] = [(c, mmul(mdiv(m, xy), ((v, 1),)) if divides(xy, m) else m) for c, m in exprs[k]]
        else:
            key, occ = what
            v = new_node("expr", [(r, m) for m, r in key])
            mine.append(len(exprs) - 1)
            for k, oc in occ.items():
                exprs[k] = replace(exprs[k], oc, v)
start = sum(expr_cost(e) for e in original)
print(f"order {order_name}: cost {start} -> {total_cost(exprs, defs)}, {reused} reuses of existing nodes, "
      f"{len(defs)} nodes, {time.time() - t0:.0f} s")
print("outputs differing from the input at a random point:",
      differing(names, original, exprs, defs, [where[o] for o in range(len(original))]))
