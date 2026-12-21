"""Rounding errors of niedoida's kernels and of the new ones, against the glued kernels in quadruple precision.

usage: accuracy.py NIEDOIDA/gto_d1_kit GLUED_DIR BENCH_WORK_DIR LABEL WORK_DIR KERNEL[,KERNEL...]

BENCH_WORK_DIR and LABEL: the objects bench_kernels.py compiled. The Boys function values are exact for the geometry;
exponents are log-uniform, and the centers are generic, pairwise equal, or all equal."""
import re
import subprocess
import sys
from multiprocessing.pool import ThreadPool
from pathlib import Path

kit, glued, bench, label, work = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4], Path(sys.argv[5])
names = sys.argv[6].split(",")
work.mkdir(parents=True, exist_ok=True)
size = {"0": 1, "1": 3, "2": 5}


def quad(n):
    text = (glued / f"{n}.cpp").read_text().replace("double", "__float128").replace("std::sqrt", "sqrtq")
    text = text.replace("std::exp", "expq").replace("std::pow", "powq").replace("M_PI", "M_PIq")
    text = re.sub(r"(?<![\w.\[])(\d+\.\d*)(?!\w)", r"\1Q", text).replace("#include <cmath>", "#include <quadmath.h>")
    (work / f"q_{n}.cpp").write_text(text.replace(f"void {n}(", f"void q_{n}("))
    subprocess.run(["g++", "-std=gnu++23", "-O0", "-w", "-c", f"{work}/q_{n}.cpp", "-o", f"{work}/q_{n}.o"], check=True)


ThreadPool(6).map(quad, names, 1)


def signature(t):
    return "(" + ",".join([t] * 16 + [f"const {t}*"] + [f"{t}*"] * 3) + ")"


call = ",".join(f"x[{i}]" for i in range(16))
main = f"""#include <quadmath.h>
#include <cstdio>
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>
typedef void F{signature("double")};
typedef void Q{signature("__float128")};
""" + "".join(f"F {n},{label}_{n};\nQ q_{n};\n" for n in names) + """
void boys(int n,__float128 T,__float128*f){ // downward recursion from the series of the highest order
  __float128 e=expq(-T),s=0,term=1/(__float128)(2*n+1);
  if(T>120){f[0]=sqrtq(M_PIq/T)/2;for(int m=0;m<n;m++)f[m+1]=((2*m+1)*f[m]-e)/(2*T);return;}
  for(int k=1;k<2000;k++){s+=term;term*=2*T/(2*n+2*k+1);if(term<s*1e-35Q)break;}
  f[n]=e*s;for(int m=n;m>0;m--)f[m-1]=(2*T*f[m]+e)/(2*m-1);}
void test(const char*name,F*f,F*h,Q*r,int N,double top){
  std::mt19937 g(3);std::uniform_real_distribution<>u(0,1);const char*geo[]={"generic","A=B","A=C,B=D","A=B=C","all equal","collinear"};
  printf("%s",name);
  for(int k=0;k<6;k++){std::vector<double>eo,en;
    for(int i=0;i<200;i++){double x[16],bs[12];__float128 X[16],B[12];
      for(int c=0;c<4;c++){x[4*c]=0.05*std::pow(top/0.05,u(g));for(int d=1;d<4;d++)x[4*c+d]=6*u(g)-3;}
      auto same=[&](int a,int b){for(int d=1;d<4;d++)x[4*b+d]=x[4*a+d];};
      if(k==1)same(0,1);if(k==2){same(0,2);same(1,3);}if(k==3||k==4){same(0,1);same(0,2);}if(k==4)same(0,3);
      if(k==5)for(int c=0;c<4;c++)x[4*c+1]=x[4*c+2]=0;
      for(int j=0;j<16;j++)X[j]=x[j];__float128 p=X[0]+X[4],q=X[8]+X[12],T=0;
      for(int d=1;d<4;d++){__float128 w=(X[0]*X[d]+X[4]*X[4+d])/p-(X[8]*X[8+d]+X[12]*X[12+d])/q;T+=w*w;}
      T*=p*q/(p+q);boys(11,T,B);for(int j=0;j<12;j++)bs[j]=B[j];
      std::vector<double>a(3*N),b(3*N);std::vector<__float128>c(3*N);
      f(""" + call + """,bs,&a[0],&a[N],&a[2*N]);h(""" + call + """,bs,&b[0],&b[N],&b[2*N]);
      r(""" + call.replace("x", "X") + """,B,&c[0],&c[N],&c[2*N]);
      double m=0,o=0,w=0;for(int j=0;j<3*N;j++){m=std::max(m,(double)fabsq(c[j]));o=std::max(o,(double)fabsq(a[j]-c[j]));w=std::max(w,(double)fabsq(b[j]-c[j]));}
      if(m<1e-20){if(w>10*o+1e-16)printf(" (zero integrals: %.0e %.0e)",o,w);continue;}eo.push_back(o/m);en.push_back(w/m);}
    if(eo.empty())continue;std::sort(eo.begin(),eo.end());std::sort(en.begin(),en.end());size_t l=eo.size();
    printf(" | %s %.0e %.0e / %.0e %.0e",geo[k],eo[l/2],en[l/2],eo[l-1],en[l-1]);}
  printf("\\n");}
int main(){puts("relative error, geometry: median old new / largest old new");
"""  # noqa: E501
for n in names:
    count = 1
    for ch in n.split("_")[2]:
        count *= size[ch]
    main += f'test("{n[13:]}",{n},{label}_{n},q_{n},{count},{20 if "2" in n.split("_")[2] else 1000});\n'
(work / "main.cc").write_text(main + "}\n")
objects = [str(o) for n in names for v in ("old", label) for o in bench.glob(f"{v}_{n}_*.o")]
subprocess.run(["g++", "-std=gnu++23", "-O1", "-w", f"{work}/main.cc", *objects, *(f"{work}/q_{n}.o" for n in names),
                "-lquadmath", "-o", f"{work}/accuracy"], check=True)
print(subprocess.run([f"{work}/accuracy"], capture_output=True, text=True, check=True).stdout, end="")
