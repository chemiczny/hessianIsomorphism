"""Merge the 6 independent Hessian blocks of a quartet into one C++ function.

usage: build_merged.py QUARTET SRC_DIR OUT.cpp

Each block (see quartets.py, `copies`) becomes a copy of the body of the generated function it calls:
- parameters are replaced by the actual (possibly permuted) inputs,
- local variables get a per-copy suffix,
- frozen variables (p, q, xP, xAB, ...) are matched numerically against those of the ABCD order: an equal
  one becomes the shared ABCD variable (e.g. p of a CDAB copy is q), an opposite one an ordinary local
  -xAB, which hessopt canonicalizes,
- outputs go to separate arrays <copy><component> (raw, before the element remaps); a transposed copy
  (quartets.copy_transposed) writes d2eexy into <copy>yx.
"""
import math
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import benchmark  # noqa: E402
from quartets import QUARTETS, copy_transposed  # noqa: E402

FROZEN = set(benchmark.DEFAULT_FROZEN)
PARAMS = ["ae", "xA", "yA", "zA", "be", "xB", "yB", "zB", "ce", "xC", "yC", "zC", "de", "xD", "yD", "zD"]
CENTER = {c: PARAMS[4 * i:4 * i + 4] for i, c in enumerate("ABCD")}
COMPONENTS = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]
DEFINITION = re.compile(r"(?:const\s+)?double\s+(\w+)\s*=\s*(.+)$")


def body_statements(path):
    text = path.read_text()
    name = re.search(r"void (\w+)\(", text)[1]
    body = benchmark.extract_function(text, name, "x")
    body = body[body.index("{") + 1:body.rindex("}")]
    body = re.sub(r"//[^\n]*", "", body)
    return [" ".join(s.split()) for s in body.split(";") if s.strip()]


def merge(quartet, src_dir):
    rng = random.Random(1)
    point = {p: rng.uniform(0.5, 2.0) for p in PARAMS}
    abcd_values, lines = {}, []
    copies = QUARTETS[quartet]["copies"]
    assert copies[0][2] == "ABCD"
    for copy, fname, order in copies:
        statements = body_statements(src_dir / f"d2_ee_{fname}.ey.cpp")
        mapping = dict(zip(PARAMS, [v for center in order for v in CENTER[center]]))
        mapping.update({m: f"{m}_{copy}" for s in statements for m in re.findall(r"double\s+(\w+)\s*=", s)})
        transposed = copy_transposed(copy, fname, order)
        mapping.update({"d2ee" + comp: copy + (comp[::-1] if transposed else comp) for comp in COMPONENTS})

        def rename(s):
            return re.sub(r"\b\w+\b", lambda m: mapping.get(m[0], m[0]), s)

        env = dict(point)
        # (no comment lines here: the hessopt parser expects every body line to be a statement)
        for statement in statements:
            target = DEFINITION.match(statement)
            if not (target and target[1] in FROZEN):
                lines.append("    " + rename(statement) + ";")
                continue
            var, expr = target[1], rename(target[2])
            value = eval(expr.replace("std::", "math."), {"math": math}, env)
            if order == "ABCD":
                mapping[var] = var
                env[var] = value
                if var not in abcd_values:
                    abcd_values[var] = value
                    lines.append(f"    const double {var} = {expr};")
                else:
                    assert math.isclose(abcd_values[var], value), var
                continue
            match = [(n, s) for n, v in abcd_values.items() for s in (1, -1) if math.isclose(s * v, value)]
            assert match, f"{copy}: no ABCD frozen variable equals {var} of order {order}"
            name, sign = match[0]
            if sign == 1:
                mapping[var] = name
            else:
                lines.append(f"    const double {mapping[var]} = -{name};")
            env[mapping[var]] = value
    return lines


def main():
    quartet, src_dir, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    lines = merge(quartet, src_dir)
    args = [f"    const double {p}" for p in PARAMS] + ["    const double* const bs"]
    args += [f"    double* const {copy}{comp}" for copy, _, _ in QUARTETS[quartet]["copies"] for comp in COMPONENTS]
    out.write_text("#include <cmath>\nnamespace {\n    const double Pi = M_PI;\n}\n"
                   f"void merged_{quartet}_hessian(\n" + ",\n".join(args) + ")\n{\n" + "\n".join(lines) + "\n}\n")


if __name__ == "__main__":
    main()
