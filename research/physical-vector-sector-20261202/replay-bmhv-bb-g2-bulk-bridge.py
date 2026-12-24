"""Parameter-first independent BMHV radial integration, two-field marked source."""
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sp
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import bmhv as B
import model as MD

def rational(n):
    z=complex(n)
    qs=[Fraction(x).limit_denominator(24576) for x in (z.real,z.imag)]
    assert all(abs(float(q)-x)<1e-9 for q,x in zip(qs,(z.real,z.imag))),z
    return sp.Rational(qs[0].numerator,qs[0].denominator)+sp.I*sp.Rational(qs[1].numerator,qs[1].denominator)

nodes={
  1:[((1,),1)],
  2:[((0,1),1/6),((1,0),1/6),((.5,.5),2/3)],
  3:[(x,1/3) for x in sorted(set(itertools.permutations((2/3,1/6,1/6))))],
}


class Parameters(B.Engine):
    def setup(self,routes,x):
        self.shift=np.array(x)@routes
        cov=(routes.T*np.array(x))@routes-np.outer(self.shift,self.shift)
        self.delta={}
        for a,b in itertools.product(range(self.NE),repeat=2):
            for mu in range(4):
                e=[0]*(4*self.NE)
                e[4*a+mu]+=1
                e[4*b+mu]+=1
                e=tuple(e)
                self.delta[e]=self.delta.get(e,0)+cov[a,b]
        self.delta={e:c for e,c in self.delta.items() if abs(c)>1e-14}
    def momvec(self,mom,axis):
        k,c=mom
        return super().momvec((k,[p-k*s for p,s in zip(c,self.shift)]),axis)
    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.0)})
    def uv(self,A,r):
        out={}
        for (m,k,e),a in A.t.items():
            s=sum(k)+r
            if s%2 or any(j%2 for j in k):
                continue
            j=s//2
            # Gamma(m-d/2-j) means an ordinary logarithmic residue or
            # a power residue proportional to the parameter variance.
            excess=2+j-m
            if excess not in (0,1):
                continue
            weight=float(Fraction(np.prod([B.dfact(q-1) for q in k]),int(np.prod([4+2*i for i in range(j)])) if j else 1))
            if excess==0:
                out[e]=out.get(e,0)+weight*a
            else:
                if self.EMAX<2 or sum(e)>0:
                    continue
                for d,c in self.delta.items():
                    f=tuple(u+v for u,v in zip(e,d))
                    out[f]=out.get(f,0)-m*c*weight*a
        return out

class ParamRing(B.Ring):
    def __init__(self,model,engine):
        super().__init__(model,engine)
        self.store={}

    def evaluate(self,terms,legs,lines,assign,ext,results):
        n=len(terms)
        routes=np.zeros((n,self.E.NE))
        for (site,_),ei in assign.items():
            if site:
                routes[site:,ext[ei][1]]+=1
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        label=(tuple(t.name for t in terms),tuple(sorted((ext[i][0]+str(i),v) for (v,s),i in assign.items())))
        for x,w in (nodes[n] if self.E.EMAX==2 else [((1/n,)*n,1)]):
            self.E.setup(routes,x)
            temp=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,terms,legs,lines,assign,ext,temp)
            if not temp:continue
            acc=self.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
            for cs,by_e in temp.items():
                for e,by_h in by_e.items():
                    for h,value in by_h.items():
                        a=acc[cs][e]
                        a[h]=a.get(h,0)+w*value

def collect(ring):
    """Read independent Cartesian monomials before adding the tree bridge."""
    p=sp.symbols("q0:4")
    v=sp.symbols("V0:4")
    l=sp.symbols("L0:4")
    out={}
    for (names,attachment),value in ring.store.items():
        for colour,by_e in value.items():
            finite=0
            for e,d in by_e.items():
                assert not any(e[:4]),"bulk momentum routing used an unexpected external slot"
                assert 0 not in d or np.max(np.abs(d[0]))<1e-12
                if 1 not in d:continue
                mom=sp.prod(x**j for x,j in zip(p,e[4:]))
                for (a,b),z in np.ndenumerate(d[1]):
                    if abs(z)>1e-12:
                        finite+=rational(-2*z)*l[a]*v[b]*mom
            pfin=sp.expand(finite)
            if pfin:
                out[names,attachment,colour]=pfin
    return out

def main():
    from collections import Counter
    ext=[("L",0,"C"),("V",1,"D")]
    core=MD.delta0()
    bulk=[MD.gaugino_gluon()]
    # The insertion carries one explicit power of g not included by Ring.run.
    # One bulk cubic contributes the second power.
    ring=ParamRing(MD.Model,Parameters(2,2))
    ring.run(core,bulk,ext,order=1)
    parameter=collect(ring)
    taylor=ParamRing(MD.Model,B.Engine(2,2))
    taylor.evaluate=lambda *args: attach(taylor,*args)
    taylor.run(core,bulk,ext,order=1)
    assert parameter==collect(taylor)
    assert len(parameter)==1
    key,amplitude=next(iter(parameter.items()))
    assert key==(("D0_hat","gg_bar"),(("L0",0),("V1",1)),
                 ((("C","x0","x1"),("D","x0","x1")),()))
    cv=MD.CV
    q,V,L=map(sp.Matrix,(sp.symbols("q0:4"),sp.symbols("V0:4"),sp.symbols("L0:4")))
    R=sp.Matrix([sp.I*(cv.XI4.T*cv.C4*G*L)[0] for G in cv.GAMMA])
    trans=q.dot(q)*sp.eye(4)-q*q.T
    core_shape=sp.expand(V.dot(trans*R))
    assert sp.expand(amplitude+sp.Rational(2,3)*core_shape)==0
    # The mathematical structure constants in the e^S engine are
    # imaginary for Hermitian generators; identify their contraction
    # F_Cxy F_Dxy with -C_adj kappa_CD.
    C=sp.Symbol("C_adj")
    restored_loop=-C*amplitude
    restored_tree=-sp.Rational(2,3)*C*core_shape
    assert sp.expand(restored_loop+restored_tree)==0
    # Tree source end from f_lin^2, with the other exterior V(p).
    p,W=map(sp.Matrix,(sp.symbols("p0:4"),sp.symbols("W0:4")))
    A,Bb=[sp.Matrix([mat[0,da] for mat in cv.SIG]) for da in range(2)]
    def src(k):
        return -(A.dot(k)*Bb-Bb.dot(k)*A)/2
    Xq, Xp=src(q),src(p)
    assert sp.expand(Xq.dot(q))==0
    bridge=sp.expand(2*sp.Rational(2,3)*C*(Xp.dot(W))*Xq.dot(R))
    assert bridge!=0
    assert sp.expand((2*sp.Rational(2,3)*C*(Xp.dot(W))*Xq.dot(trans*R))-q.dot(q)*bridge)==0
    receipt={"record":list(key),"uncontracted_finite":str(amplitude),
             "reference_transverse_coefficient_before_colour":"-2/3",
             "bulk_restoring_tree_coefficient_after_colour_over_Cadj":"-2/3",
             "loop_bridge":str(bridge),"tree_bridge":str(-bridge),
             "cores_equal_taylor_and_parameter":True,"restored_sum_zero":True}
    print(json.dumps(receipt,indent=2))

def attach(ring,terms,legs,lines,assign,ext,results):
    label=(tuple(t.name for t in terms),tuple(sorted((ext[j][0]+str(j),v) for (v,_),j in assign.items())))
    vals=ring.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
    B.Ring.evaluate(ring,terms,legs,lines,assign,ext,vals)

if __name__=="__main__":
    main()
