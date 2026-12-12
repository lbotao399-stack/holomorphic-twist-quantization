"""Direct convergent simplex quadrature for five unit-power massless routes."""
from itertools import product
from math import factorial
from pathlib import Path
import subprocess
import tempfile
import numpy as np
import sympy as S

KERNEL=r'''
#include <algorithm>
#include <array>
#include <cstdio>
#include <vector>
using E=std::array<double,4>;
int main() {
    int n;
    if (std::scanf("%d",&n)!=1 || n<1) return 1;
    std::vector<double> u(n),w(n);
    for(int j=0;j<n;++j) if(std::scanf("%lf%lf",&u[j],&w[j])!=2) return 2;
    int p[5]={0,1,2,3,4};
    long double rv=0,iv=0;
    do {
        for(int a=0;a<n;++a) for(int b=0;b<n;++b)
        for(int c=0;c<n;++c) for(int d=0;d<n;++d) {
            double y[5]={1,u[a],u[a]*u[b],u[a]*u[b]*u[c],u[a]*u[b]*u[c]*u[d]};
            double den=1+y[1]+y[2]+y[3]+y[4], inv=1/den, mass=0;
            double x0=0,x1=0,x2=0,x3=0;
            for(int i=1;i<5;++i) y[i]*=inv;
            y[0]=inv;
            for(int i=0;i<5;++i) {
                const auto &ri=R[p[i]];
                x0-=y[i]*ri[0]; x1-=y[i]*ri[1]; x2-=y[i]*ri[2]; x3-=y[i]*ri[3];
                for(int j=0;j<i;++j) mass+=y[i]*y[j]*A[p[i]][p[j]];
            }
            double z=1/mass, t=z*z, inv2=inv*inv;
            double pref=w[a]*w[b]*w[c]*w[d]*u[a]*u[a]*u[a]*u[b]*u[b]*u[c]*inv2*inv2*inv;
            rv+=pref*z*(t*real0(x0,x1,x2,x3)+z*real1(x0,x1,x2,x3)+real2(x0,x1,x2,x3));
            iv+=pref*z*(t*imag0(x0,x1,x2,x3)+z*imag1(x0,x1,x2,x3)+imag2(x0,x1,x2,x3));
        }
    } while(std::next_permutation(p,p+5));
    std::printf("%.17Lg %.17Lg\n",rv,iv);
}
'''
def csv(row):
    return ",".join(map(str,row))

def implement(routes,raw):
    x=S.symbols("x0:4",real=True)
    poly=S.expand(sum(S.sympify(z)*S.prod(t**v for t,v in zip(x,k)) for k,z in raw))
    assert S.Poly(poly,*x).total_degree()<=5
    def cfunc(f):
        # Nested Horner emits arithmetic rather than integer powers.
        v=S.horner(f,x)
        return S.ccode(v)
    defs=[]
    for j in range(3):
        w=S.Rational(factorial(2-j),4**j*factorial(j))
        re,im=S.expand(poly*w).as_real_imag()
        defs.extend(f"inline double {name}{j}(double x0,double x1,double x2,double x3){{return {cfunc(f)};}}"
                    for name,f in (("real",re),("imag",im)))
        poly=S.expand(sum(S.diff(poly,t,2) for t in x))
    assert poly==0
    lines=["#include <cmath>",
           "static const double R[5][4]={"+csv("{"+csv(r)+"}" for r in routes)+"};",
           "static const double A[5][5]={"+csv("{"+csv(sum((a-b)**2 for a,b in zip(s,t)) for t in routes)+"}" for s in routes)+"};"]
    return "\n".join(lines+defs)+KERNEL

def evaluate(routes,raw,levels):
    with tempfile.TemporaryDirectory(prefix="simplex-five-") as td:
        c=Path(td)/"direct.cc"; exe=Path(td)/"direct"
        c.write_text(implement(routes,raw))
        subprocess.run(["g++","-O3","-std=c++17",str(c),"-o",str(exe)],check=True)
        values=[]
        for n in levels:
            t,w=np.polynomial.legendre.leggauss(n)
            t=(t+1)/2
            d=t*t+(1-t)*(1-t)
            u=t*t/d
            weights=w*t*(1-t)/(d*d)
            inp=str(n)+"\n"+"".join(f"{v:.17g} {g:.17g}\n" for v,g in zip(u,weights))
            r=subprocess.run([str(exe)],input=inp,text=True,check=True,capture_output=True)
            a,b=map(float,r.stdout.split()); values.append(complex(a,b))
        return values
