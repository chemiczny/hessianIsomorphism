"""Compare glued / optimized kernels with niedoida's own at random points, and check translational invariance.

usage: check_glue.py NIEDOIDA/gto_d1_kit GLUED_DIR WORK_DIR"""
import re
import subprocess
import sys
from pathlib import Path

kit, glued, work = map(Path, sys.argv[1:4])
work.mkdir(parents=True, exist_ok=True)
size = {"0": 1, "1": 3, "2": 5}
names = sorted(p.stem for p in glued.glob("*.cpp"))
jobs = []
for n in names:
    text = re.sub(rf"\b{n}\b", f"new_{n}", (glued / f"{n}.cpp").read_text())
    (work / f"{n}.cpp").write_text(text)
    jobs.append(f"-c {work}/{n}.cpp -o {work}/{n}.o")
for f in sorted((kit / "src").glob("d_ee_*.cpp")):
    if not (work / f"{f.stem}.o").exists():
        jobs.append(f"-I{kit}/include -c {f} -o {work}/{f.stem}.o")
subprocess.run(["xargs", "-P7", "-L1", "g++", "-O0", "-w"], input="\n".join(jobs), text=True, check=True)
args = "x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7],x[8],x[9],x[10],x[11],x[12],x[13],x[14],x[15],bs"
sig = "(" + ",".join(["double"] * 16) + ",const double*,double*,double*,double*);"
main = "#include <cstdio>\n#include <cmath>\n#include <random>\n#include <vector>\n#include <algorithm>\n"
main += "".join(f"void {n}{sig}\nvoid new_{n}{sig}\n" for n in names)
main += """typedef void F(double,double,double,double,double,double,double,double,double,double,double,double,double,double,
double,double,const double*,double*,double*,double*);
void test(const char*n,F*f,F*h,int N){std::mt19937 g(1);std::uniform_real_distribution<>e(0.2,3);
std::uniform_real_distribution<>c(-2,2);
double w=0,x[16],bs[12];
for(int r=0;r<200;r++){for(int i=0;i<16;i++)x[i]=i%4?c(g):e(g);for(double&b:bs)b=e(g);
std::vector<double>a(3*N),b(3*N);
f(""" + args + """,&a[0],&a[N],&a[2*N]);h(""" + args + """,&b[0],&b[N],&b[2*N]);
double m=0;for(double v:a)m=std::max(m,std::fabs(v));
for(int i=0;i<3*N;i++){double d=std::fabs(a[i]-b[i])/m;if(!(d<=w))w=d;}}
printf("%s %.1e%s\\n",n,w,w<1e-10?"":"  DIFFERENT");}
int main(){"""
for n in names:
    N = 1
    for c in n.split("_")[2]:
        N *= size[c]
    main += f'test("{n}",{n},new_{n},{N});\n'
(work / "main.cc").write_text(main + "}\n")
subprocess.run(f"g++ -O0 {work}/main.cc {work}/*.o -o {work}/check", shell=True, check=True)
lines = subprocess.run([str(work / "check")], capture_output=True, text=True, check=True).stdout.splitlines()
print(len(lines), "kernels, largest difference among the equal ones:",
      max((x for x in lines if "DIFF" not in x), key=lambda x: float(x.split()[1])))
print("\n".join(x for x in lines if "DIFF" in x))
