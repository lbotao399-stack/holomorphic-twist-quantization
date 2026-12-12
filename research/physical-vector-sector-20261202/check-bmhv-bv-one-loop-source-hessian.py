#!/usr/bin/env python3
"""Exact finite-dimensional parity/sign tests for the BV one-loop source Ward identity."""
from collections import defaultdict
from pathlib import Path
import json

import sympy as S

x,U,V,s=S.symbols("x U V s", real=True)
# Parity order: an odd insertion source, then u, v, and x's antifield.
rho,u,v,X=1,2,4,8

def parity(m):
    return m.bit_count()%2

def reorder(a,b):
    return (-1)**sum((b&((1<<i)-1)).bit_count() for i in range(4) if a&(1<<i))

class Grass:
    def __init__(self,z=0):
        self.d=z.d.copy() if isinstance(z,Grass) else (
               {k:y for k,w in z.items() if (y:=S.cancel(w))} if isinstance(z,dict) else
               ({0:S.sympify(z)} if z else {}))
    def __add__(self,b):
        res=self.d.copy()
        for k,y in Grass(b).d.items():res[k]=res.get(k,0)+y
        return Grass(res)
    __radd__=__add__
    def __neg__(self):return Grass({k:-v for k,v in self.d.items()})
    def __sub__(self,b):return self+-Grass(b)
    def __rsub__(self,b):return Grass(b)+-self
    def __mul__(self,b):
        z=defaultdict(lambda:0)
        for ma,ca in self.d.items():
            for mb,cb in Grass(b).d.items():
                if not ma&mb:z[ma|mb]+=reorder(ma,mb)*ca*cb
        return Grass(z)
    __rmul__=__mul__
    def odd(self,k):
        return Grass({a^k:reorder(k,a^k)*val for a,val in self.d.items() if a&k})
    def diff(self,k):
        return Grass({a:S.diff(val,k) for a,val in self.d.items()})
    def plug(self,k,v):
        return Grass({a:val.subs(k,v) for a,val in self.d.items()})
    def invers(self):
        c=self.d[0]; inv=Grass(1/c); n=(self-c)*inv
        ans=term=Grass(1)
        for _ in range(4):
            term=-n*term
            ans+=term
        ans=inv*ans
        assert self*ans==Grass(1),(self.d,ans.d,(self*ans).d)
        return ans
    def log(self):
        c=self.d[0]
        n=(self-c)*Grass(1/c)
        ans=Grass(S.log(c)); term=Grass(1)
        for i in range(1,5):
            term=term*n
            ans+=term*S.Rational((-1)**(i+1),i)
        return ans
    def __eq__(self,r):return self.d==Grass(r).d
    def __bool__(self):return bool(self.d)

def delta(a):
    return a.odd(X).diff(x)-a.diff(U).odd(u)-a.diff(V).odd(v)

def bracket(a,b):
    if not a: return Grass()
    p,={parity(k) for k in a.d}
    return (-1)**p*(delta(a*b)-delta(a)*b-(-1)**p*a*delta(b))

r,u0,v0,X0=map(lambda t:Grass({t:1}),(rho,u,v,X))

def one_loop(I):
    # Gaussian over one bosonic fluctuation y and two odd fluctuations
    # eta,zeta. Its quadratic part is A*y^2/2+y*(M*eta+N*zeta)+B*eta*zeta.
    A=I.diff(x).diff(x)
    M=-I.odd(u).diff(x)
    N=-I.odd(v).diff(x)
    B=I.odd(u).odd(v)
    schur=B+(M*N)*A.invers()
    return -S.Rational(1,2)*(-A).log()+schur.log()

def tan(I,J):
    # Coefficient with the test spurion written on the left; J can be odd.
    eps=S.symbols("h",real=True)
    if not J:return Grass()
    grade,={parity(t) for t in J.d}
    if grade:
        return one_loop(I+r*J).odd(rho)
    return one_loop(I+J*eps).diff(eps).plug(eps,0)

def data(m):
    return {str(k):str(v) for k,v in sorted(m.d.items())}

def main():
    assert bracket(Grass(x),X0)==Grass(1)
    assert bracket(u0,Grass(U))==Grass(1)
    assert bracket(v0,Grass(V))==Grass(1)
    assert bracket(Grass(V),v0)==Grass(-1)
    tests=[]
    for a,b,z in ((1,2,1),(-1,3,2),(2,1,-1)):
        I=Grass(-x*x/2+a*V*x)+u0*v0*(1+b*x+V)+X0*u0*(x+x*x*V*z)
        O=Grass(x*x+x*V*V)+u0*v0*(x*z+a*V)+X0*u0*(b+a*x+V)
        M=bracket(I,I)*S.Rational(1,2)
        dM=bracket(I,O)
        det=one_loop(I)
        ordinary=bracket(I,det)
        breaking=tan(I,M)
        jac=delta(I)
        assert ordinary==jac+breaking,(data(ordinary),data(jac),data(breaking))
        # Differentiate both determinant rho-insertion factors independently:
        # the s derivative inserts O'' at fixed M as well as the derivative dM.
        incoming=tan(I,O)
        oa=bracket(I,incoming)
        ob=bracket(O,det)
        def source_second_variation():
            det=one_loop(I+O*s+r*M)
            return det.diff(s).plug(s,0).odd(rho)
        cut=tan(I,dM)
        bulk=source_second_variation()
        local=delta(O)
        assert oa+ob==local+cut+bulk,(data(oa+ob),data(local+cut+bulk))
        assert all((M,jac,cut,bulk,local,oa,ob))
        # Evaluate exact rational coefficients at a generic point: the universal
        # algebra assertion already ran with all commuting coordinates symbolic.
        values=lambda q:data(q.plug(x,1).plug(V,1))
        tests.append({"parameters":[a,b,z],"ordinary_source_part":values(oa),
                      "ordinary_bulk_part":values(ob),"source_mark":values(cut),
                      "bulk_defect_on_source_cycle":values(bulk),"jacobian":values(local),
                      "ordinary_equals_marked_plus_jacobian":True,
                      "omitting_bulk_gives_nonzero_remainder":bool(bulk),
                      "omitting_jacobian_gives_nonzero_remainder":bool(local)})
    p=Path(__file__).resolve().parent/"out/bmhv-bv-one-loop-source-hessian.json"
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps({"grading":"one even field, two odd fields; left canonical BV pairs",
                             "ward_signs_verified_symbolically":True,"tests":tests},indent=2)+"\n")
    print("All exact source Ward checks passed with graded Gaussian and nonzero Jacobian.",flush=True)

if __name__=="__main__":main()
