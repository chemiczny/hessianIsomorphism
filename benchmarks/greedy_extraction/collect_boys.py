"""Collect every output by the Boys values: out = sum_m lam * c * F_m, c normalized (first coefficient 1).

usage: collect_boys.py OUTPUTS.json COEFFICIENTS.json
writes the distinct coefficient polynomials c (for greedy.py) and prints the cost of assembling the outputs from them
(one multiplication c * F_m, one more for lam other than +-1, the additions over m)"""
import json
import sys
from fractions import Fraction

outputs = json.load(open(sys.argv[1]))
coefficients, assembly, count = {}, 0, 0
for d in outputs:
    by_f = {}
    for a, b, m in d:
        f = [v for v in m if v.startswith("F")]
        assert len(f) == 1 and m[f[0]] == 1, "the outputs are linear in F_m"
        by_f.setdefault(f[0], []).append((Fraction(a, b), tuple(sorted((k, e) for k, e in m.items() if k != f[0]))))
    for ts in by_f.values():
        ts.sort(key=lambda t: t[1])
        lam = ts[0][0]
        coefficients.setdefault(tuple((m, c / lam) for c, m in ts), len(coefficients))
        assembly += 1 + (abs(lam) != 1)
        count += 1
    assembly += len(by_f) - 1
json.dump([[[c.numerator, c.denominator, dict(m)] for m, c in key] for key in coefficients], open(sys.argv[2], "w"))
print(f"{count} coefficient polynomials, {len(coefficients)} distinct up to a factor, assembly cost {assembly}")
