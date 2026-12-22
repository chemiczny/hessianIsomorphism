"""Shared by the scripts of this directory: sparse polynomials with rational coefficients, the cost model, divisor
matching, the check at a random point and the C++ writer.

A monomial is a sorted tuple of (variable index, exponent); a polynomial ("expression") is a list of
(Fraction coefficient, monomial). Variables 0 .. len(names) - 1 are the inputs; new variables get the next indices and
are defined in `defs`: ("cube", x, y) for x * y, ("scaled", c, x) for c * x, or ("expr", k) for exprs[k]."""
import json
import random
from collections import defaultdict
from fractions import Fraction

# variable groups: the bra pair, the ket pair, the rest (W = P - Q and the Boys values F_m)
BRA = ("al", "be", "p", "ip", "Rx", "Ry", "Rz")
KET = ("ga", "de", "q", "iq", "Kx", "Ky", "Kz")


def load(path):
    """(input names, expressions) of an outputs file written by expand.py or collect_boys.py"""
    raw = json.load(open(path))
    names = sorted({n for d in raw for t in d for n in t[2]})
    index = {n: i for i, n in enumerate(names)}
    exprs = [[(Fraction(a, b), tuple(sorted((index[n], e) for n, e in m.items()))) for a, b, m in d] for d in raw]
    return names, exprs


def groups(names, three=True):
    """group of every input: "b" (bra), "k" (ket, only with three groups) or "r" (the rest)"""
    return {i: "b" if n in BRA else "k" if three and n in KET else "r" for i, n in enumerate(names)}


def cgroup_of(group, vs):
    """group of a candidate: the common group of its variables, or "m" (mixed)"""
    gs = {group[v] for v in vs}
    return gs.pop() if len(gs) == 1 else "m"


def deg(m):
    return sum(e for _, e in m)


def term_cost(c, m):
    """multiplications of c * x1 * ... * xd: d - 1, plus one for a coefficient other than +-1"""
    d = deg(m)
    return 0 if d == 0 else d - 1 + (abs(c) != 1)


def expr_cost(e):
    return sum(term_cost(c, m) for c, m in e) + max(len(e) - 1, 0)


def mdiv(m, g):
    gd = dict(g)
    return tuple((v, e - gd.get(v, 0)) for v, e in m if e - gd.get(v, 0))


def divides(g, m):
    md = dict(m)
    return all(md.get(v, 0) >= e for v, e in g)


def mgcd(a, b):
    bd = dict(b)
    return tuple((v, min(e, bd[v])) for v, e in a if v in bd)


def mmul(a, b):
    d = dict(a)
    for v, e in b:
        d[v] = d.get(v, 0) + e
    return tuple(sorted(d.items()))


def normalize(terms):
    """divisor key of a sum of terms: cube-free, first coefficient 1, as ((monomial, coefficient), ...)"""
    g = terms[0][1]
    for c, m in terms[1:]:
        g = mgcd(g, m)
    ts = sorted((mdiv(m, g), c) for c, m in terms)
    return tuple((m, c / ts[0][1]) for m, c in ts)


def occurrences(key, e):
    """disjoint occurrences of cofactor * scale * key in expression e: [(cofactor, scale, term indices)]"""
    idx = {m: i for i, (c, m) in enumerate(e)}
    m1, r1 = key[0]
    used, occ = set(), []
    for i, (c, m) in enumerate(e):
        if i in used or not divides(m1, m):
            continue
        cof, lam, ids = mdiv(m, m1), c / r1, [i]
        for mk, rk in key[1:]:
            j = idx.get(mmul(cof, mk))
            if j is None or j in used or e[j][0] != lam * rk:
                break
            ids.append(j)
        else:
            if not used.intersection(ids):
                used.update(ids)
                occ.append((cof, lam, ids))
    return occ


def saving(e, occ):
    """operations saved in e when every occurrence becomes one term cofactor * scale * v"""
    return sum(sum(term_cost(*e[i]) for i in ids) + len(ids) - 1 - (deg(cof) + (abs(lam) != 1))
               for cof, lam, ids in occ)


def replace(e, occ, v, scale=1):
    drop, new = set(), []
    for cof, lam, ids in occ:
        drop.update(ids)
        new.append((lam * scale, mmul(cof, ((v, 1),))))
    acc = defaultdict(Fraction)
    for c, m in [t for i, t in enumerate(e) if i not in drop] + new:
        acc[m] += c
    return [(c, m) for m, c in acc.items() if c]


def total_cost(exprs, defs):
    return sum(expr_cost(e) for e in exprs) + sum(1 for d in defs.values() if d[0] != "expr")


PRIME = (1 << 61) - 1


def input_values(names, seed=1):
    """random values of the inputs mod PRIME that respect be = 1 - al, de = 1 - ga, ip = 1 / p, iq = 1 / q"""
    rnd = random.Random(seed)
    value = {i: rnd.randrange(2, PRIME) for i in range(len(names))}
    index = {n: i for i, n in enumerate(names)}
    for x, y, f in (("be", "al", lambda a: 1 - a), ("de", "ga", lambda a: 1 - a),
                    ("ip", "p", lambda a: pow(a, PRIME - 2, PRIME)), ("iq", "q", lambda a: pow(a, PRIME - 2, PRIME))):
        if x in index and y in index:
            value[index[x]] = f(value[index[y]]) % PRIME
    return value


def coefficient_value(c):
    return c.numerator % PRIME * pow(c.denominator, PRIME - 2, PRIME) % PRIME


def differing(names, original, exprs, defs, outputs):
    """number of outputs (exprs[outputs[k]] against original[k]) that differ at a random point mod 2^61 - 1
    (with be = 1 - al, de = 1 - ga, ip = 1 / p, iq = 1 / q)"""
    prime = PRIME
    value = input_values(names)

    def var(v):
        if v not in value:
            d = defs[v]
            if d[0] == "cube":
                value[v] = var(d[1]) * var(d[2]) % prime
            elif d[0] == "scaled":
                value[v] = coefficient_value(d[1]) * var(d[2]) % prime
            else:
                value[v] = ev(exprs[d[1]])
        return value[v]

    def ev(e):
        total = 0
        for c, m in e:
            t = c.numerator * pow(c.denominator, prime - 2, prime)
            for v, k in m:
                t = t * pow(var(v), k, prime) % prime
            total += t
        return total % prime

    return sum(ev(o) != ev(exprs[k]) for o, k in zip(original, outputs))


def write_cpp(path, names, exprs, defs, outputs):
    """the result as a C++ function for hessopt: be = 1 - al, de = 1 - ga, ip = 1 / p, iq = 1 / q are definitions,
    so that hessopt knows these identities"""
    def literal(c):
        if c.denominator == 1:
            return f"{c.numerator}"
        f = repr(float(c))
        return f if Fraction(f) == c else f"({c.numerator}.0 / {c.denominator}.0)"

    def name(v):
        return names[v] if v < len(names) else f"V{v}"

    def term(c, m):
        fs = [name(v) for v, e in m for _ in range(e)]
        s = " * ".join(fs) if fs else "1"
        if c == 1:
            return s
        return f"{literal(c)} * {s}" if fs else literal(c)

    def esum(e):
        s = ""
        for c, m in e:
            t = term(abs(c), m)
            s += ((" - " if c < 0 else " + ") + t) if s else ("-" + t if c < 0 else t)
        return s or "0"

    order, seen = [], set()

    def visit(v):
        if v in seen or v < len(names):
            return
        seen.add(v)
        d = defs[v]
        deps = {"cube": lambda: [d[1], d[2]], "scaled": lambda: [d[2]],
                "expr": lambda: [u for c, m in exprs[d[1]] for u, _ in m]}[d[0]]()
        for u in deps:
            visit(u)
        order.append(v)

    for k in outputs:
        for c, m in exprs[k]:
            for u, _ in m:
                visit(u)
    defined = {"be": "1 - al", "de": "1 - ga", "ip": "1 / p", "iq": "1 / q"}
    inputs = ["al", "ga", "p", "q"]
    inputs += [n for n in names if n not in defined and n not in inputs]
    lines = ["void greedy("] + [f"    const double {x}," for x in inputs] + ["    double* const out)", "{"]
    lines += [f"    const double {n} = {rhs};" for n, rhs in defined.items()]
    for v in order:
        d = defs[v]
        if d[0] == "cube":
            rhs = f"{name(d[1])} * {name(d[2])}"
        elif d[0] == "scaled":
            rhs = f"{literal(d[1])} * {name(d[2])}"
        else:
            rhs = esum(exprs[d[1]])
        lines.append(f"    const double {name(v)} = {rhs};")
    lines += [f"    out[{i}] += {esum(exprs[k])};" for i, k in enumerate(outputs)]
    open(path, "w").write("\n".join(lines + ["}"]) + "\n")
