"""Hand-designed generator of the merged (pp|ss) ERI gradient (centers A, B, C), same signature as merged_glued.cpp.
dP raises the Hermite index of R_tuv; dR acts on the E coefficients only (K on a plain exponential)."""
import itertools, sys
from functools import lru_cache
ORDER = tuple(int(c) for c in (sys.argv[3] if len(sys.argv) > 3 else "012"))
lines, known = [], {}

def emit(expr):
    if expr not in known:
        known[expr] = f"C{len(known)}"
        lines.append(f"    const double {known[expr]} = {expr};")
    return known[expr]
def mul(a, b):
    if a == "0" or b == "0": return "0"
    if a == "1": return b
    if b == "1": return a
    return emit(" * ".join(sorted((a, b))))
def add(a, b):
    if a == "0": return b
    if b == "0": return a
    return emit(" + ".join(sorted((a, b))))
def sub(a, b):
    if b == "0": return a
    assert a != "0"
    return emit(f"{a} - {b}")

X = "xyz"
p, q = emit("ae + be"), emit("ce + de")
ip, iq = emit(f"1 / {p}"), emit(f"1 / {q}")
al, be_, ga = mul("ae", ip), mul("be", ip), mul("ce", iq)
de_ = mul("de", iq)
h = emit(f"1 / (2 * {p})")   # not 0.5 * ip: hessopt does not know that 2 * 0.5 = 1 and misses equal outputs
mbe = mul("-1", be_)
R = [emit(f"{d}A - {d}B") for d in X]
K = [emit(f"{d}C - {d}D") for d in X]
P = [add(mul(al, f"{d}A"), mul(be_, f"{d}B")) for d in X]
Q = [add(mul(ga, f"{d}C"), mul(de_, f"{d}D")) for d in X]
W = [sub(a, b) for a, b in zip(P, Q)]
mu2, nu2 = mul("-2", mul("ae", be_)), mul("-2", mul("ce", de_))    # -2 mu, -2 nu
sR, sK = [mul(mu2, r) for r in R], [mul(nu2, k) for k in K]
def dot(u, v): return add(add(mul(u[0], v[0]), mul(u[1], v[1])), mul(u[2], v[2]))
ex = emit(f"std::exp( {mul('0.5', add(dot(sR, R), dot(sK, K)))})")
pq = emit(f"{p} + {q}")
pref = mul(mul(emit("2 * std::pow(Pi, 2.5)"), ex), mul(mul(ip, iq), emit(f"1 / std::sqrt( {pq})")))
m2a = mul("-2", mul(mul(p, q), emit(f"1 / {pq}")))   # -2 alpha
F, s = [], pref
for m in range(4):
    F.append(mul(s, f"bs[{m}]"))
    if m < 3: s = mul(s, m2a)

@lru_cache(None)
def r(n, m=0):
    if n == (0, 0, 0): return F[m]
    d = min((i for i in range(3) if n[i]), key=lambda i: (n[i] != 1, n[i], i))
    n1 = tuple(c - (i == d) for i, c in enumerate(n))
    v = mul(W[d], r(n1, m + 1))
    if n1[d]:
        n2 = tuple(c - (i == d) for i, c in enumerate(n1))
        v = add(v, mul(str(n1[d]), r(n2, m + 1)))
    return v

@lru_cache(None)
def E(d, i, j, k):
    """[E_0, E_1, ..] of the 1D pair (i, j), k-th derivative in R, without the exponential."""
    PA, PB = mul(mbe, R[d]), mul(al, R[d])
    if k == 0:
        if i + j == 0: return ["1"]
        if i + j == 1: return [PA if i else PB, h]
        return [add(mul(PA, PB), h), mul(h, add(PA, PB)), mul(h, h)]
    # d^k (f e) with d e = s e, ds = mu2 : f_k = f_{k-1}' + s f_{k-1}
    out = [mul(sR[d], c) for c in E(d, i, j, k - 1)]
    for t, c in enumerate(dE(d, i, j, k - 1)): out[t] = add(out[t], c)
    return out
@lru_cache(None)
def dE(d, i, j, k):
    """derivative of the polynomial part E(d,i,j,k)"""
    if k == 1:   # (f' + s f)' = f'' + mu2 f + s f'
        f, f1 = E(d, i, j, 0), dE(d, i, j, 0)
        out = [add(mul(mu2, a), mul(sR[d], b)) for a, b in zip(f, f1)]
        if i + j == 2: out[0] = add(out[0], mul("-2", mul(al, be_)))
        return out
    if i + j == 0: return ["0"]
    if i + j == 1: return [mbe if i else al, "0"]
    return [mul("-2", mul(mul(al, be_), R[d])), mul(h, sub(al, be_)), "0"]

@lru_cache(None)
def contract(spec, n):
    for d in ORDER:
        if spec[d] != (0, 0, 0):
            rest = tuple((0, 0, 0) if i == d else c for i, c in enumerate(spec))
            v = "0"
            for t, c in enumerate(E(d, *spec[d])):
                v = add(v, mul(c, contract(rest, tuple(x + t * (i == d) for i, x in enumerate(n)))))
            return v
    return r(n)
def u(*ds): return tuple(sum(d == i for d in ds) for i in range(3))
def I(a, b, k, n):
    k = u(*k)
    return contract(tuple((int(a == d), int(b == d), k[d]) for d in range(3)), u(*n))

out = {}
for a, b in itertools.product(range(3), repeat=2):
    e, eT, i0 = 3 * a + b, 3 * b + a, I(a, b, (), ())
    for x in range(3):
        dP = I(a, b, (), (x,))
        dA = add(mul(al, dP), I(a, b, (x,), ()))
        out["A", x, e] = dA
        out["B", x, eT] = sub(dP, dA)
        out["C", x, e] = sub(mul(sK[x], i0), mul(ga, dP))
head = open(sys.argv[1]).read()
head = head[:head.index("{\n    const double xAB")]
with open(sys.argv[2], "w") as f:
    f.write(head + "{\n" + "\n".join(lines) + "\n")
    for (B, x, e), v in sorted(out.items()): f.write(f"    g{X[x]}{B}[{e}] += {v};\n")
    f.write("}\n")
