"""Merge the 6 generated block functions of the (pp|ps) Hessian into one C++ function.

usage: build_merged.py SRC_DIR OUT.cpp

Each block call becomes a copy of the generated body:
- parameters are replaced by the actual (possibly permuted) inputs,
- local variables get a per-copy suffix,
- frozen variables (p, q, xP, xAB, ...) get a per-*argument-order* suffix and are defined once per
  argument order, so copies called with the same center order share them,
- outputs go to separate arrays <copy><component> (raw, before the derived index remaps).
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import benchmark  # noqa: E402

src_dir, out = Path(sys.argv[1]), Path(sys.argv[2])
FROZEN = set(benchmark.DEFAULT_FROZEN)
PARAMS = ["ae", "xA", "yA", "zA", "be", "xB", "yB", "zB", "ce", "xC", "yC", "zC", "de", "xD", "yD", "zD"]
CENTER = {"A": ["ae", "xA", "yA", "zA"], "B": ["be", "xB", "yB", "zB"],
          "C": ["ce", "xC", "yC", "zC"], "D": ["de", "xD", "yD", "zD"]}
COMPONENTS = ["xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz"]

# copy name, generated file, center order the function is called with
COPIES = [("AA", "d2_ee_ppps_AA", "ABCD"), ("AB", "d2_ee_ppps_AB", "ABCD"), ("AC", "d2_ee_ppps_AC", "ABCD"),
          ("BB", "d2_ee_ppps_AA", "BACD"), ("BC", "d2_ee_ppps_AC", "BACD"), ("CC", "d2_ee_pspp_AA", "CDAB")]


def body_statements(path):
    text = path.read_text()
    name = re.search(r"void (\w+)\(", text)[1]
    body = benchmark.extract_function(text, name, "x")
    body = body[body.index("{") + 1:body.rindex("}")]
    body = re.sub(r"//[^\n]*", "", body)
    return [" ".join(s.split()) for s in body.split(";") if s.strip()]


# Frozen variables are symmetric functions of the centers: swapping A<->B leaves p, q, P, Q unchanged,
# and the bra<->ket swap (CDAB) exchanges p<->q and P<->Q. Map every frozen variable to the equal one of
# the ABCD order, so all copies share the same atoms.
SWAP_BRA_KET = {"p": "q", "q": "p", "xP": "xQ", "yP": "yQ", "zP": "zQ", "xQ": "xP", "yQ": "yP", "zQ": "zP"}


def canonical_frozen(name, order):
    if order in ("ABCD", "BACD"):
        if name in ("xAB", "yAB", "zAB", "xCD", "yCD", "zCD") and order != "ABCD":
            raise ValueError("antisymmetric frozen variable under A<->B: not handled")
        return name
    if order == "CDAB":
        if name not in SWAP_BRA_KET:
            raise ValueError(f"no bra/ket mapping for {name}")
        return SWAP_BRA_KET[name]
    raise ValueError(order)


lines, defined_frozen = [], set()
for copy, fname, order in COPIES:
    actual = [v for center in order for v in CENTER[center]]
    mapping = dict(zip(PARAMS, actual))
    statements = body_statements(src_dir / f"{fname}.ey.cpp")
    locals_ = {m for s in statements for m in re.findall(r"double\s+(\w+)\s*=", s)}
    for name in locals_:
        mapping[name] = f"{canonical_frozen(name, order)}_ABCD" if name in FROZEN else f"{name}_{copy}"
    for comp in COMPONENTS:
        mapping["d2ee" + comp] = copy + comp
    # (no comment lines here: the hessopt parser expects every body line to be a statement)
    for statement in statements:
        target = re.match(r"(?:const\s+)?double\s+(\w+)\s*=", statement)
        if target and target[1] in FROZEN:
            key = f"{canonical_frozen(target[1], order)}_ABCD"
            if key in defined_frozen:
                continue  # already defined by an earlier copy with the same center order
            defined_frozen.add(key)
        lines.append("    " + re.sub(r"\b\w+\b", lambda m: mapping.get(m[0], m[0]), statement) + ";")

args = [f"    const double {p}" for p in PARAMS] + ["    const double* const bs"]
args += [f"    double* const {copy}{comp}" for copy, _, _ in COPIES for comp in COMPONENTS]
out.write_text("#include <cmath>\nnamespace {\n    const double Pi = M_PI;\n}\n"
               "void merged_ppps_hessian(\n" + ",\n".join(args) + ")\n{\n" + "\n".join(lines) + "\n}\n")
print("frozen variables:", sorted(defined_frozen))
