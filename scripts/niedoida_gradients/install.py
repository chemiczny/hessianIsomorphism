"""Replace the stage files of niedoida's d_ee kernels by the optimized ones.

usage: install.py SPLIT_DIR NIEDOIDA/gto_d1_kit CLANG_FORMAT

The kernel stays in the file of its old driver, e.g. d_ee_ppps_A4.ey.cpp; the parts of a split kernel go to
d_ee_dddd_A4_1.ey.cpp, ... The files of the old stages are deleted; CMakeLists.txt and gto_d1.hpp are updated.
The wrong and unused eri_gradient_2120_4 is deleted (see glue.py)."""
import re
import subprocess
import sys
from pathlib import Path

split, kit, clang_format = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
files = {}  # function -> file
for f in sorted((kit / "src").glob("d_ee_*.cpp")):
    for name in re.findall(r"^void (\w+)\(", f.read_text(), re.M):
        files[name] = f
kernels = [n for n in files if re.fullmatch(r"eri_gradient_\d{4}_\d", n)]
BROKEN = "eri_gradient_2120_4"
assert len(kernels) == 54
kernels = [k for k in kernels if k == BROKEN or (split / f"{k}.cpp").exists()]  # the others stay as they are

cmake, header = kit / "CMakeLists.txt", kit / "include/gto_d1_kit/gto_d1.hpp"
sources, declarations = cmake.read_text(), header.read_text()


def remove(name):
    """delete the file of a function, its entry in CMakeLists.txt and its declaration"""
    global sources, declarations
    files[name].unlink()
    sources, count = re.subn(rf"^\s*src/{re.escape(files[name].name)}\n", "", sources, flags=re.M)
    assert count == 1, name
    declarations, count = re.subn(rf"^void {name}\([^;]*;\n\n?", "", declarations, flags=re.M)
    assert count == 1, name


written = []
for kernel in kernels:
    driver = files[kernel]
    for name, f in files.items():
        if re.fullmatch(kernel + r"_(ints|vr|et|hr)", name):
            assert f != driver
            remove(name)
    if kernel == BROKEN:
        remove(kernel)
        continue
    parts = sorted(split.glob(f"{kernel}_*.cpp"), key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    names = [driver.name]
    driver.write_text((split / f"{kernel}.cpp").read_text())
    written.append(driver)
    old = re.search(rf"^void {kernel}\([^;]*;\n", declarations, re.M)
    new = old[0]
    for part in parts:
        k = part.stem.rsplit("_", 1)[1]
        target = driver.with_name(driver.name.replace(".ey.cpp", f"_{k}.ey.cpp"))
        target.write_text(part.read_text())
        written.append(target)
        names.append(target.name)
        new += "\n" + old[0].replace(f"void {kernel}(", f"void {part.stem}(").replace(
            "    double* const gx,", "    double* const t,\n    double* const gx,")
    assert not parts or "const t," in new
    declarations = declarations.replace(old[0], new)
    line = f"    src/{driver.name}\n"
    assert sources.count(line) == 1, line
    sources = sources.replace(line, "".join(f"    src/{n}\n" for n in names))

dispatcher = files["two_electrons_gradient_ddps_D"]
text = dispatcher.read_text()
start, end = text.index("        // (dp|ds): the generated kernel"), text.index("        double tx[")
dispatcher.write_text(text[:start] + """        // (dp|ds): there is no kernel for the derivative with respect to D (the
        // generated one was wrong).  The integrals depend only on the
        // differences of the centres, so it is minus the sum of the
        // derivatives with respect to A, B and C.
""" + text[end:])
cmake.write_text(sources)
header.write_text(declarations)
subprocess.run(["xargs", "-P6", "-n8", clang_format, "-i", "-style=file"], input="\n".join(map(str, written)),
               text=True, check=True)
print(len(written), "files written")
