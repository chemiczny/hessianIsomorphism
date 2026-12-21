"""Glue niedoida's d_ee gradient kernels (4 stages: ints, vr, et, hr + a driver) into one function each.

usage: glue.py NIEDOIDA/gto_d1_kit/src OUT_DIR        (writes OUT_DIR/<kernel>.cpp)"""
import re
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path

FUNCTION = re.compile(r"^void (\w+)\(([^)]*)\)\s*\{(.*?)^\}", re.M | re.S)
STAGES = ("ints", "vr", "et", "hr")
ARRAY = re.compile(r"\b(g|vr[xyz]|et[xyz]|hr[xyz])\[(\d+)\]")
HEADER = "#include <cmath>\nnamespace {\n    const double Pi = M_PI;\n}\n"


def functions(src):
    """{name: (file, parameters, body)} of the two-electron kernels and their stages"""
    found = {}
    for path in sorted(Path(src).glob("d_ee_*.cpp")):
        for name, parameters, body in FUNCTION.findall(path.read_text()):
            assert name not in found, name
            found[name] = (path.name, parameters, body)
    return found


def kernels(found):
    """eri_gradient_2120_4 is wrong and unused (its _et stage never stores its results): the dispatcher of (dp|ds)
    takes minus the sum of the derivatives with respect to A, B and C, which is also faster than a kernel of its own"""
    return [n for n in found if re.fullmatch(r"eri_gradient_\d{4}_\d", n) and n != "eri_gradient_2120_4"]


def exact_sqrt(match):
    """sqrt(0.5625) = 0.75, sqrt(0.75) = 0.5 * sqrt(3): rational factors that hessopt can combine with others"""
    value = Fraction(match[1])
    n = value.numerator * value.denominator
    square = max(k for k in range(1, isqrt(n) + 1) if n % (k * k) == 0)
    factor = Fraction(square, value.denominator)
    assert Fraction(str(float(factor))) == factor, match[0]
    literal = str(factor) if factor.denominator == 1 else str(float(factor))
    rest = n // square ** 2
    return literal if rest == 1 else f"({literal} * std::sqrt({rest}))"


def statements(body):
    body = re.sub(r"//[^\n]*", "", body)
    body = re.sub(r"std::sqrt\((\d+\.?\d*)\)", exact_sqrt, body)
    return [" ".join(s.split()) for s in body.split(";") if s.strip()]


def glue(name, found):
    lines = glued_statements(name, found)
    return function(name, found[name][1], lines)


def function(name, parameter_text, lines):
    parameters = ",\n".join("    " + " ".join(p.split()) for p in parameter_text.split(","))
    return HEADER + f"void {name}(\n{parameters})\n{{\n" + "\n".join("    " + x for x in lines) + "\n}\n"


def glued_statements(name, found):
    definitions, slots, lines = {}, {}, []

    def stage(body, suffix):
        local = {}

        def rename(text):
            text = ARRAY.sub(lambda m: slots[m[0]], text)
            return re.sub(r"\b[A-Za-z_]\w*\b", lambda m: local.get(m[0], m[0]), text)

        for s in statements(body):
            if m := re.fullmatch(r"const double (\w+) = (.+)", s):
                var, expr = m[1], rename(m[2])
                if re.fullmatch(r"\w+", expr) and expr in definitions:
                    local[var] = expr  # a value loaded from the previous stage
                    continue
                target = var
                while target in definitions and definitions[target] != expr:
                    target += suffix
                local[var] = target
                if target not in definitions:
                    definitions[target] = expr
                    lines.append(f"const double {target} = {expr};")
            elif (m := re.fullmatch(r"(\w+\[\d+\]) = (.+)", s)) and ARRAY.fullmatch(m[1]):
                value = rename(m[2])
                if value not in definitions:
                    target = "S" + re.sub(r"\W", "_", m[1]) + "v"
                    definitions[target] = value
                    lines.append(f"const double {target} = {value};")
                    value = target
                slots[m[1]] = value
            elif m := re.fullmatch(r"(g[xyz]\[\d+\]) \+= (.+)", s):
                lines.append(f"{m[1]} += {rename(m[2])};")
            elif not re.fullmatch(r"double \w+\[\d+\]", s):
                raise ValueError(f"{name}: unexpected statement {s[:100]}")

    driver = found[name][2]
    calls = re.findall(r"\b(" + name + r"_\w+)\(", driver)
    assert [c.rsplit("_", 1)[1] for c in calls if not c.endswith("ints")] == list(STAGES[1:]), calls
    # the driver's own statements before the first call, then the stages, then the driver's loads and updates
    call = re.compile(r"\b" + name + r"_\w+\([^)]*\);")
    first = call.search(driver).start()
    stage(driver[:first], "_d")
    for c in calls:
        stage(found[c][2], "_" + c.rsplit("_", 1)[1])
    stage(call.sub("", driver[first:]), "_d")
    return lines


if __name__ == "__main__":
    found = functions(sys.argv[1])
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    for kernel in kernels(found):
        (out / f"{kernel}.cpp").write_text(glue(kernel, found))
    print(len(kernels(found)), "kernels")
