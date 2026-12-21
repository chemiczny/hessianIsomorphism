"""Time kernels against niedoida's own ones in one program, compiled with niedoida's release flags.

usage: bench_kernels.py NIEDOIDA/gto_d1_kit WORK_DIR KERNEL[,KERNEL...] LABEL=DIR [LABEL=DIR ...]"""
import re
import subprocess
import sys
import time
from multiprocessing.pool import ThreadPool
from pathlib import Path

FLAGS = "-m64 -std=c++23 -pthread -ffast-math -O3 -DNDEBUG -w"
kit, work, names = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3].split(",")
variants = dict(a.split("=") for a in sys.argv[4:])
work.mkdir(parents=True, exist_ok=True)
sources = {}
for f in (kit / "src").glob("d_ee_*.cpp"):
    text = f.read_text()
    m = re.search(r"^void (eri_gradient_\d{4}_\d)", text, re.M)
    if m:
        for n in names:
            if m[1] == n:
                sources.setdefault(("old", n), []).append((f, text))
for label, folder in variants.items():
    for n in names:
        for f in sorted(Path(folder).glob(f"{n}*.cpp")):
            text = f.read_text().replace('#include "gto_d1_kit/gto_d1.hpp"', '#include "decl.hpp"')
            sources.setdefault((label, n), []).append((f, re.sub(r"\beri_gradient_", f"{label}_eri_gradient_", text)))
args17 = ",".join(["double"] * 16 + ["const double*"] + ["double*"] * 3)
parts = {re.search(r"^void (\w+)\(", t, re.M)[1] for (l, n), fs in sources.items() if l != "old" for _, t in fs}
(work / "decl.hpp").write_text("#pragma once\n" + "".join(
    f"void {p}({args17 + (',double*' if re.search(r'_[0-9]{4}_[0-9]_', p) else '')});\n" for p in sorted(parts)))


def build(job):
    (label, n), k, text = job
    src, obj = work / f"{label}_{n}_{k}.cpp", work / f"{label}_{n}_{k}.o"
    if not (obj.exists() and src.exists() and src.read_text() == text):
        src.write_text(text)
        start = time.time()
        r = subprocess.run(f"/usr/bin/time -f %M g++ {FLAGS} -I{kit}/include -I{work} -c {src} -o {obj}", shell=True,
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stderr[:2000]
        (work / f"{label}_{n}_{k}.cost").write_text(f"{time.time() - start:.2f} {int(r.stderr.split()[-1]) / 1024:.0f}")
    s, mb = (work / f"{label}_{n}_{k}.cost").read_text().split()
    return label, n, float(s), float(mb), str(obj)


built = ThreadPool(6).map(build, [(key, k, text) for key, fs in sources.items() for k, (_, text) in enumerate(fs)], 1)
labels = ["old", *variants]
size = {"0": 1, "1": 3, "2": 5}
main = """#include <cstdio>
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>
#include <chrono>
#include "gto_d1_kit/gto_d1.hpp"
#include "decl.hpp"
typedef void F(""" + args17 + """);
void test(const char*n,std::vector<F*>f,int N){std::mt19937 g(1);std::uniform_real_distribution<>e(0.2,3),c(-2,2);const int M=64;
std::vector<double>x(16*M),bs(12*M),a(3*N),b(3*N);for(int i=0;i<16*M;i++)x[i]=i%4?c(g):e(g);for(double&v:bs)v=e(g);
auto call=[&](F*h,int r,std::vector<double>&o){const double*y=&x[16*(r%M)];h(y[0],y[1],y[2],y[3],y[4],y[5],y[6],y[7],y[8],y[9],
y[10],y[11],y[12],y[13],y[14],y[15],&bs[12*(r%M)],&o[0],&o[N],&o[2*N]);};
std::vector<double> best(f.size(),1e9),worst(f.size(),0);
for(int r=0;r<M;r++){std::fill(a.begin(),a.end(),0.);call(f[0],r,a);double m=0;for(double v:a)m=std::max(m,std::fabs(v));
for(size_t k=1;k<f.size();k++){std::fill(b.begin(),b.end(),0.);call(f[k],r,b);for(int i=0;i<3*N;i++)worst[k]=std::max(worst[k],std::fabs(a[i]-b[i])/m);}}
for(size_t k=0;k<f.size();k++){int reps=16;auto run=[&]{auto s=std::chrono::steady_clock::now();for(int r=0;r<reps;r++)call(f[k],r,b);
return std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-s).count();};while(run()<3000)reps*=2;
for(int q=0;q<9;q++)best[k]=std::min(best[k],run()/reps);}
printf("%s",n);for(double t:best)printf(" %.3f",t);printf(" |");for(size_t k=1;k<f.size();k++)printf(" %.0e",worst[k]);printf("\\n");fflush(stdout);}
int main(){"""  # noqa: E501
for n in names:
    count = 1
    for ch in n.split("_")[2]:
        count *= size[ch]
    main += f'test("{n}",{{{n},' + ",".join(f"{v}_{n}" for v in variants) + f"}},{count});\n"
(work / "main.cc").write_text(main + "}\n")
objs = " ".join(o for *_, o in built)
subprocess.run(f"g++ {FLAGS} -I{kit}/include -I{work} {work}/main.cc {objs} -o {work}/bench", shell=True, check=True)
if "BUILD_ONLY" not in __import__("os").environ:
    print("kernel, us:", *labels, "| largest relative difference")
    print(subprocess.run([str(work / "bench")], capture_output=True, text=True, check=True).stdout, end="")
for label in labels:
    mine = [b for b in built if b[0] == label]
    print(f"compile {label}: total {sum(b[2] for b in mine):.0f} s, slowest file {max(b[2] for b in mine):.1f} s, "
          f"most memory {max(b[3] for b in mine):.0f} MB, {len(mine)} files")
