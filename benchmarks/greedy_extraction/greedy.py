"""Greedy extraction of common parts from expanded polynomials, all outputs at once.

Each step takes the candidate with the largest (weighted) saving over all expressions and replaces all its disjoint
occurrences by a new variable, whose definition can be split further in later steps:
- x * y: two variables of one term (also x^2); saving = number of terms - 1;
- a divisor g * (b1 + r * b2) from every pair of terms of one expression (g = their common monomial), matched in all
  expressions with any cofactor and scale; saving = what its occurrences save - the cost of the divisor;
- with --kernels also kernels: all terms of an expression that contain one variable, divided by their common monomial;
- with --scaled also c * x: a coefficient |c| != 1 and a variable of one term; saving = number of terms - 1.

With --recognize every changed expression is first reduced with the nodes that already exist (before any new
candidate is chosen): a sub-product of a term, or a pair of terms divided by their common monomial, whose value at
three random points (with be = 1 - al, de = 1 - ga, ip = 1 / p, iq = 1 / q) is lambda times the value of an existing
node (or a constant, or zero) is replaced by lambda * node, whenever that is cheaper. --lookahead N tries the N best
candidates and adds --reuse-weight times what recognition saves right after each.

A candidate is "pure" if all its variables are in one group (bra pair / ket pair / W and F_m) and "mixed" otherwise;
new variables inherit the group. The best rule found: --group-weight 2 --phased --groups 3.

usage: greedy.py OUTPUTS.json [options]          (see --help)"""
import argparse
import heapq
import random
import time
from fractions import Fraction
from collections import defaultdict
from itertools import product

from common import (PRIME, coefficient_value, differing, divides, expr_cost, groups, input_values, load, mdiv, mgcd,
                    mmul, normalize, occurrences, replace, saving, term_cost, total_cost, write_cpp)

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
parser.add_argument("--scaled", action="store_true", help="also candidates c * x")
parser.add_argument("--recognize", action="store_true", help="reduce changed expressions with existing nodes")
parser.add_argument("--max-sub-degree", type=int, default=7, help="largest sub-product tried by --recognize")
parser.add_argument("--lookahead", type=int, default=0,
                    help="with --recognize: try the N best candidates, count what recognition saves after each")
parser.add_argument("--reuse-weight", type=float, default=1.0, help="factor of the saving found by --lookahead")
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
scaled_count, rkeys, pending = defaultdict(int), defaultdict(set), set()

# values of all variables at three random points (two give the scale-free key value1 / value2, one confirms)
points = [input_values(names, seed) for seed in (1, 2, 3)]
value = {v: tuple(p[v] for p in points) for v in range(len(names))}
ONE, ZERO = "one", "zero"
by_ratio = {ONE: None, ZERO: None}   # key -> the first node with this key (None: a constant / zero)
mval_memo, sub_memo, pair_memo, ratio_memo = {}, {}, {}, {}


def inv(a):
    return pow(a, PRIME - 2, PRIME)


def ratio_key(val):
    if not val[0] and not val[1]:
        return ZERO
    if not val[1]:
        return None
    r = val[0] * inv(val[1]) % PRIME
    return ONE if r == 1 else r


def mval(m):
    if m not in mval_memo:
        r = [1, 1, 1]
        for v, e in m:
            for i in range(3):
                r[i] = r[i] * pow(value[v][i], e, PRIME) % PRIME
        mval_memo[m] = tuple(r)
    return mval_memo[m]


def tval(c, m):
    cv = coefficient_value(c)
    return tuple(cv * x % PRIME for x in mval(m))


def var_ratio(v):
    """value1 / value2 of a variable (no variable is zero at the random points)"""
    if v not in ratio_memo:
        ratio_memo[v] = value[v][0] * inv(value[v][1]) % PRIME
    return ratio_memo[v]


def sub_keys(m):
    """[(key, sub-monomial)] of the sub-products of m of degree 2 .. --max-sub-degree"""
    if m not in sub_memo:
        out = []
        rs = [var_ratio(v) for v, _ in m]
        for es in product(*[range(e + 1) for _, e in m]):
            if 2 <= sum(es) <= args.max_sub_degree:
                r = 1
                for x, n in zip(rs, es):
                    r = r * pow(x, n, PRIME) % PRIME if n > 1 else r * x % PRIME if n else r
                out.append((ONE if r == 1 else r, tuple((v, x) for (v, _), x in zip(m, es) if x)))
        sub_memo[m] = out
    return sub_memo[m]


def pair_parts(a, b):
    g = mgcd(a[1], b[1])
    ra, rb = (a[0], mdiv(a[1], g)), (b[0], mdiv(b[1], g))
    va, vb = tval(*ra), tval(*rb)
    return g, tuple((x + y) % PRIME for x, y in zip(va, vb))


def pair_key(a, b):
    if (a, b) not in pair_memo:
        pair_memo[(a, b)] = ratio_key(pair_parts(a, b)[1])
    return pair_memo[(a, b)]


def rational(a):
    """the fraction n / d (|n|, d < 2^30) equal to a mod PRIME, by rational reconstruction"""
    r0, r1, s0, s1 = PRIME, a % PRIME, 0, 1
    while r1 >= 1 << 30:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    if not s1 or abs(s1) >= 1 << 30:
        return None
    return Fraction(r1, s1)


def deps(v):
    d = defs[v]
    return [d[1], d[2]] if d[0] == "cube" else [d[2]] if d[0] == "scaled" else [u for c, m in exprs[d[1]] for u, _ in m]


def depends(v, o):
    """does v use o (directly or not)?"""
    stack, seen = [v], set()
    while stack:
        u = stack.pop()
        if u == o:
            return True
        if (u >= len(names) or u < 0) and u not in seen:
            seen.add(u)
            stack.extend(deps(u))
    return False


def match(val, o):
    """(lambda, node) with val = lambda * value(node) (node None: a constant), or None"""
    key = ratio_key(val)
    if key == ZERO:
        return Fraction(0), None
    if key not in by_ratio:
        return None
    v = by_ratio[key]
    base = (1, 1, 1) if v is None else value[v]
    lam = rational(val[0] * inv(base[0]))
    if lam is None or coefficient_value(lam) * base[2] % PRIME != val[2]:
        return None
    if v is not None and o is not None and depends(v, o):
        return None
    return lam, v


def register_value(v):
    d = defs[v]
    if d[0] == "cube":
        value[v] = tuple(a * b % PRIME for a, b in zip(value[d[1]], value[d[2]]))
    elif d[0] == "scaled":
        value[v] = tuple(coefficient_value(d[1]) * a % PRIME for a in value[d[2]])
    else:
        acc = [0, 0, 0]
        for c, m in exprs[d[1]]:
            acc = [(x + y) % PRIME for x, y in zip(acc, tval(c, m))]
        value[v] = tuple(acc)


def register(v):
    """value of the new node v; with --recognize also its key, and the expressions where it may be used"""
    register_value(v)
    key = ratio_key(value[v])
    if args.recognize and key is not None and key not in by_ratio:
        by_ratio[key] = v
        pending.update(rkeys.get(key, ()))


def merge(e):
    acc = defaultdict(Fraction)
    for c, m in e:
        acc[m] += c
    return [(c, m) for m, c in acc.items() if c]


def times(lam, g, v):
    return lam, (g if v is None else mmul(g, ((v, 1),)))


def reduce_once(e, o):
    """one replacement by an existing node that saves operations, or None"""
    for i, (c, m) in enumerate(e):
        best = None
        for key, s in sub_keys(m):
            if key in by_ratio and (r := match(mval(s), o)):
                lam, v = r
                new = times(c * lam, mdiv(m, s), v)
                gain = term_cost(c, m) - term_cost(*new)
                if gain > 0 and (best is None or gain > best[0]):
                    best = (gain, new)
        if best:
            steps["recognized product"] += 1
            return merge(e[:i] + [best[1]] + e[i + 1:])
    for i in range(len(e)):
        for j in range(i + 1, len(e)):
            if pair_key(e[i], e[j]) in by_ratio:
                g, val = pair_parts(e[i], e[j])
                if r := match(val, o):
                    new = times(r[0], g, r[1])
                    gain = term_cost(*e[i]) + term_cost(*e[j]) + 1 - (term_cost(*new) if new[0] else -1)
                    if gain > 0:
                        steps["recognized sum"] += 1
                        rest = [t for x, t in enumerate(e) if x not in (i, j)]
                        return merge(rest + ([new] if new[0] else []))
    return None


def reduce_local(e, o, fresh, key):
    """reduce_once restricted to terms in fresh and to the sub-products / pairs with the given key"""
    for i, (c, m) in enumerate(e):
        best = None
        for k2, s in sub_keys(m):
            if (k2 == key or ((c, m) in fresh and k2 in by_ratio)) and (r := match(mval(s), o)):
                new = times(c * r[0], mdiv(m, s), r[1])
                gain = term_cost(c, m) - term_cost(*new)
                if gain > 0 and (best is None or gain > best[0]):
                    best = (gain, new)
        if best:
            fresh.add(best[1])
            return merge(e[:i] + [best[1]] + e[i + 1:])
    for i in range(len(e)):
        for j in range(i + 1, len(e)):
            if e[i] not in fresh and e[j] not in fresh and pair_key(e[i], e[j]) != key:
                continue
            if pair_key(e[i], e[j]) in by_ratio:
                g, val = pair_parts(e[i], e[j])
                if r := match(val, o):
                    new = times(r[0], g, r[1])
                    gain = term_cost(*e[i]) + term_cost(*e[j]) + 1 - (term_cost(*new) if new[0] else -1)
                    if gain > 0:
                        fresh.add(new)
                        rest = [t for x, t in enumerate(e) if x not in (i, j)]
                        return merge(rest + ([new] if new[0] else []))
    return None


def rewrite(kind, what, v, e):
    if kind == "cube":
        x, y = what
        xy = ((x, 2),) if x == y else tuple(sorted(((x, 1), (y, 1))))
        return [(c, mmul(mdiv(m, xy), ((v, 1),)) if divides(xy, m) else m) for c, m in e]
    if kind == "scaled":
        c, x = what
        return [(cm / c, mmul(mdiv(m, ((x, 1),)), ((v, 1),))) if abs(cm) == c and divides(((x, 1),), m)
                else (cm, m) for cm, m in e]
    return None


def lookahead_gain(kind, what):
    """operations that recognition saves right after the candidate is applied (beyond its own saving)"""
    global temp_id
    temp_id -= 1        # a fresh negative index: the memos never see the same index with another value
    v = temp_id
    if kind == "div":
        key, occ = what
        exprs.append([(r, m) for m, r in key])
        defs[v] = ("expr", len(exprs) - 1)
        owner[len(exprs) - 1] = v
        touched = {k: replace(exprs[k], o, v) for k, o in occ.items()}
        touched[len(exprs) - 1] = exprs[-1]
    else:
        defs[v] = ("cube", *what) if kind == "cube" else ("scaled", *what)
        col = 0 if kind == "cube" else 2
        touched = {k: rewrite(kind, what, v, exprs[k]) for k, p in per_expr.items() if what in p[col]}
    register_value(v)
    rk = ratio_key(value[v])
    added = rk is not None and rk not in by_ratio
    if added:
        by_ratio[rk] = v
        for k in rkeys.get(rk, ()):
            touched.setdefault(k, exprs[k])
    gain = 0
    for k, e in touched.items():
        before, fresh = expr_cost(e), {t for t in e if any(u == v for u, _ in t[1])}
        while (r := reduce_local(e, owner.get(k), fresh, rk)) is not None:
            e = r
        gain += before - expr_cost(e)
    if added:
        del by_ratio[rk]
    del defs[v], value[v]
    if kind == "div":
        exprs.pop()
        del owner[len(exprs)]
    return gain


def recognize():
    while pending:
        k = pending.pop()
        if k not in per_expr:
            continue
        e, changed = exprs[k], False
        while (r := reduce_once(e, owner.get(k))) is not None:
            e, changed = r, True
        if changed:
            remove_expr(k)
            exprs[k] = e
            add_expr(k)
            pending.discard(k)


owner, temp_id = {}, 0
for v0 in range(len(names)):
    by_ratio.setdefault(ratio_key(value[v0]), v0)


def candidates_of(k):
    e, cubes, ks, scs, rks = exprs[k], defaultdict(int), defaultdict(int), defaultdict(int), set()
    for c, m in e:
        vs, ex = [v for v, _ in m], dict(m)
        if args.scaled and abs(c) != 1:
            for v in vs:
                scs[(abs(c), v)] += 1
        if args.recognize:
            rks.update(key for key, _ in sub_keys(m))
        for a in range(len(vs)):
            if ex[vs[a]] >= 2:
                cubes[(vs[a], vs[a])] += 1
            for b in range(a + 1, len(vs)):
                cubes[(vs[a], vs[b])] += 1
    for i in range(len(e)):
        for j in range(i + 1, len(e)):
            ks[normalize([e[i], e[j]])] += 1
            if args.recognize:
                rks.add(pair_key(e[i], e[j]))
    if args.kernels and len(e) > 2:
        for v in {v for c, m in e for v, _ in m}:
            ts = [(c, m) for c, m in e if dict(m).get(v)]
            if len(ts) > 2:
                ks[normalize(ts)] += 1
    return cubes, ks, scs, rks


def add_expr(k):
    cubes, ks, scs, rks = candidates_of(k)
    per_expr[k] = (cubes, ks, scs, rks)
    for x, n in cubes.items():
        cube_count[x] += n
    for x, n in scs.items():
        scaled_count[x] += n
    for key, n in ks.items():
        keys[key][k] = n
        key_count[key] += n
    for key in rks:
        rkeys[key].add(k)
        if key in by_ratio:
            pending.add(k)


def remove_expr(k):
    cubes, ks, scs, rks = per_expr.pop(k)
    for x, n in cubes.items():
        cube_count[x] -= n
        if not cube_count[x]:
            del cube_count[x]
    for x, n in scs.items():
        scaled_count[x] -= n
        if not scaled_count[x]:
            del scaled_count[x]
    for key in rks:
        rkeys[key].discard(k)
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


steps = defaultdict(int)
for k in range(len(exprs)):
    add_expr(k)
while True:
    if args.recognize:
        recognize()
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
    for (c, x), n in scaled_count.items():
        if n > 1 and allowed(group[x]):
            cands.append((score(n - 1, group[x], n, 1), "scaled", (c, x)))
    if not cands and phases and phase < len(phases) - 1:
        phase += 1
        continue
    if not cands:
        break
    cands.sort(key=lambda c: -c[0])
    if args.lookahead and args.recognize:
        top = [(sc + args.reuse_weight * lookahead_gain(kind, what), kind, what)
               for sc, kind, what in cands[:args.lookahead]]
        cands[:args.lookahead] = sorted(top, key=lambda c: -c[0])
    _, kind, what = rng.choice(cands[:args.top_k])
    v, nvar = nvar, nvar + 1
    if kind == "cube":
        x, y = what
        defs[v] = ("cube", x, y)
        group[v] = cgroup((x, y))
        register(v)
        xy = ((x, 2),) if x == y else tuple(sorted(((x, 1), (y, 1))))
        for k in [k for k, p in per_expr.items() if (x, y) in p[0]]:
            remove_expr(k)
            exprs[k] = [(c, mmul(mdiv(m, xy), ((v, 1),)) if divides(xy, m) else m) for c, m in exprs[k]]
            add_expr(k)
        steps["x*y"] += 1
    elif kind == "scaled":
        c, x = what
        defs[v], group[v] = ("scaled", c, x), group[x]
        register(v)
        for k in [k for k, p in per_expr.items() if (c, x) in p[2]]:
            remove_expr(k)
            exprs[k] = [(cm / c, mmul(mdiv(m, ((x, 1),)), ((v, 1),))) if abs(cm) == c and divides(((x, 1),), m)
                        else (cm, m) for cm, m in exprs[k]]
            add_expr(k)
        steps["c*x"] += 1
    else:
        key, occ = what
        exprs.append([(r, m) for m, r in key])
        defs[v] = ("expr", len(exprs) - 1)
        owner[len(exprs) - 1] = v
        group[v] = cgroup([u for m, r in key for u, _ in m])
        register(v)
        add_expr(len(exprs) - 1)
        pending.add(len(exprs) - 1)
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
