"""Compute the finite BMHV bulk-defect triangle and its restored bb bridge."""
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
    p,q=sp.symbols("p0:4"),sp.symbols("q0:4")
    u,v=sp.symbols("U0:4"),sp.symbols("V0:4")
    l=sp.symbols("L0:4")
    out={}
    for key,colours in ring.store.items():
        for colour,by_e in colours.items():
            finite=0
            for e,d in by_e.items():
                assert not any(e[:4]),"unexpected routing for the gaugino slot"
                assert 0 not in d or np.max(np.abs(d[0]))<1e-12
                if 1 not in d:continue
                mom=sp.prod(x**j for x,j in zip(p+q,e[4:]))
                for (a,b,c),z in np.ndenumerate(d[1]):
                    if abs(z)>1e-12:
                        finite+=rational(-2*z)*l[a]*u[b]*v[c]*mom
            expr=sp.expand(finite)
            if expr:out[key,colour]=expr
    return out

def main():
    ext=[("L",0,"C"),("V",1,"D"),("V",2,"E")]
    src=MD.delta0()
    ordinary=[MD.gaugino_gluon(),MD.gaugino_gluon()]
    # Insertion order is external to the ring enumerator's valence count.
    ring=ParamRing(MD.Model,Parameters(3,1))
    ring.run(src,ordinary,ext,order=2)
    parameter=collect(ring)
    taylor=ParamRing(MD.Model,B.Engine(3,1))
    taylor.evaluate=lambda *args: attach(taylor,*args)
    taylor.run(src,ordinary,ext,order=2)
    assert parameter==collect(taylor)
    assert len(parameter)==2
    word=((("C","x0","x1"),("D","x0","x2"),("E","x1","x2")),())
    assert set(parameter)=={
        ((("D0_hat","gg_bar","gg_bar"),(("L0",0),("V1",1),("V2",2))),word),
        ((("D0_hat","gg_bar","gg_bar"),(("L0",0),("V1",2),("V2",1))),word)}
    cv=MD.CV
    p,q,U,V,L=map(sp.Matrix,(sp.symbols("p0:4"),sp.symbols("q0:4"),
                              sp.symbols("U0:4"),sp.symbols("V0:4"),sp.symbols("L0:4")))
    R=sp.Matrix([sp.I*(cv.XI4.T*cv.C4*G*L)[0] for G in cv.GAMMA])
    ps=(-p-q,p,q)
    vs=(R,U,V)
    def parity(w):
        return (-1)**sum(w[a]>w[b] for a in range(3) for b in range(a+1,3))
    # Six ordered terms in the variation of the cubic part of +1/4 F^2.
    variation=sp.expand(sum(parity((a,b,c))*sp.I*ps[a].dot(vs[b])*vs[a].dot(vs[c])
                            for a,b,c in itertools.permutations(range(3))))
    assert all(sp.expand(expr+sp.Rational(2,3)*variation)==0 for expr in parameter.values())
    C=sp.Symbol("C_adj")
    # F_Aij F_Bik F_Cjk = -C_adj F_ABC/2 in Hermitian-generator conventions.
    loop=sp.expand(sum(parameter.values())*(-C/2))
    counterterm=-sp.Rational(2,3)*C*variation
    assert sp.expand(loop+counterterm)==0
    r,W=map(sp.Matrix,(sp.symbols("r0:4"),sp.symbols("W0:4")))
    A,Bb=[sp.Matrix([m[0,a] for m in cv.SIG]) for a in range(2)]
    def X(k):
        return -(A.dot(k)*Bb-Bb.dot(k)*A)/2
    # q is incoming at the bulk vector slot and -q at the source slot.
    # q^2 is deliberately LEFT OUT of the numerator; no locality assumed.
    subs=dict(zip(V,X(-q)))
    sewn=sp.expand(2*X(r).dot(W)*loop.subs(subs,simultaneous=True))
    restoring=sp.expand(2*X(r).dot(W)*counterterm.subs(subs,simultaneous=True))
    assert sewn!=0 and sp.expand(sewn+restoring)==0
    remainder=sp.rem(sewn,q.dot(q),q[0])
    print(json.dumps({
      "nonzero_remainder_modulo_bridge_denominator":remainder!=0,
      "graph_records":len(parameter),"ordinary_pole_records":0,
      "ordered_attachments":[k[0][1] for k in parameter],
      "uncontracted_coefficient_per_orientation_over_cubic_variation":"-2/3",
      "transverse_bulk_restoration_coefficient_after_colour_over_Cadj":"-2/3",
      "cartesian_uncontracted_finite":str(next(iter(parameter.values()))),
      "cartesian_sewn_numerator_terms":len(sp.Add.make_args(sewn)),
      "taylor_and_parameter_agree":True,"restored_sum_zero_at_independent_source_transfer":True},indent=2))

def attach(ring,terms,legs,lines,assign,ext,results):
    label=(tuple(t.name for t in terms),tuple(sorted((ext[j][0]+str(j),v) for (v,_),j in assign.items())))
    vals=ring.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
    B.Ring.evaluate(ring,terms,legs,lines,assign,ext,vals)

if __name__=="__main__":
    main()
