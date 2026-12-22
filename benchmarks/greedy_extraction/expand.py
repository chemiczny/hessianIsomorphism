"""The (pp|ss) Hessian of benchmarks/ppss_generator/gen_hessian.py as exact polynomials.

The generator's own recurrences are run on sympy expressions instead of strings, in independent variables: al, be,
ga, de (alpha = a/p, beta = b/p, gamma = c/q, delta = d/q), p, q, R = A - B, K = C - D, W = P - Q and F0..F4 (Boys
values times the prefactor and (-2 alpha)^m, as in the generator). 1/p and 1/q are written ip and iq.

usage: expand.py OUT_DIR
writes OUT_DIR/outputs.json (the 258 distinct outputs, be and de independent, equal outputs merged using
be = 1 - al, de = 1 - ga) and OUT_DIR/outputs.pickle ({output: sympy expression} with be, de independent, and with
be = 1 - al, de = 1 - ga) for structure.py"""
import json
import pickle
import sys
from pathlib import Path

import sympy as sp

GENERATOR = Path(__file__).resolve().parents[1] / "ppss_generator" / "gen_hessian.py"
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
source = GENERATOR.read_text()
body = source[source.index("@lru_cache(None)\ndef r("):source.index("head = open(sys.argv[1])")]
al, ga, p, q = sp.symbols("al ga p q", positive=True)
be, de = sp.symbols("be de")


def run(beta, delta):
    """{(block, x, y, element): expression} with the given beta and delta"""
    def c(x):
        return sp.Rational(x) if isinstance(x, str) else x

    namespace = {
        "mul": lambda a, b: sp.expand(c(a) * c(b)), "add": lambda a, b: sp.expand(c(a) + c(b)),
        "sub": lambda a, b: sp.expand(c(a) - c(b)),
        "R": sp.symbols("Rx Ry Rz"), "K": sp.symbols("Kx Ky Kz"), "W": sp.symbols("Wx Wy Wz"),
        "F": sp.symbols("F0:5"), "al": al, "ga": ga, "be_": beta, "de_": delta, "h": 1 / (2 * p), "mbe": -beta,
        "mu2": -2 * al * beta * p, "nu2": -2 * ga * delta * q, "ORDER": (0, 1, 2), "X": "xyz",
    }
    namespace["sR"] = [namespace["mu2"] * x for x in namespace["R"]]
    namespace["sK"] = [namespace["nu2"] * x for x in namespace["K"]]
    exec("import itertools\nfrom functools import lru_cache\n" + body, namespace)
    return {k: sp.expand(v) for k, v in namespace["out"].items()}


independent, constrained = run(be, de), run(1 - al, 1 - ga)
pickle.dump({"independent": independent, "constrained": constrained}, open(out / "outputs.pickle", "wb"))
groups = {}
for k in sorted(independent):
    if independent[k] != 0:
        groups.setdefault(sp.srepr(constrained[k]), []).append(independent[k])
data = []
for g in groups.values():
    terms = []
    for t in sp.Add.make_args(min(g, key=lambda v: len(sp.Add.make_args(v)))):
        c, m = t.as_coeff_Mul()
        c, mono = sp.Rational(c), {}
        for f in sp.Mul.make_args(m):
            b, e = f.as_base_exp()
            name, e = str(b), int(e)
            if name in ("p", "q") and e < 0:
                name, e = "i" + name, -e
            mono[name] = mono.get(name, 0) + e
        terms.append([int(c.p), int(c.q), mono])
    data.append(terms)
json.dump(data, open(out / "outputs.json", "w"))
print(len(independent), "outputs,", len(data), "distinct,", sum(map(len, data)), "terms")
