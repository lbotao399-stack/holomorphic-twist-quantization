"""Replay the rigid-degree-two minus-antifield selection and mixing diagrams."""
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

def collect(ring,ext):
    axes=[sp.symbols("L0:4")]+([sp.symbols("V0:4")] if len(ext)==3 else [])
    p=sp.symbols(f"p0:{4*len(ext)}")
    result={}
    for key,colours in ring.store.items():
        for colour,by_e in colours.items():
            finite=0
            for e,d in by_e.items():
                assert 0 not in d or np.max(np.abs(d[0]))<1e-12
                if 1 not in d:continue
                mom=sp.prod(x**j for x,j in zip(p,e))
                for ix,z in np.ndenumerate(d[1]):
                    if abs(z)>1e-12:
                        finite+=rational(-2*z)*mom*sp.prod(a[j] for a,j in zip(axes,ix))
            finite=sp.expand(finite)
            if finite:result[key,colour]=finite
    return result

def verify_spin_row():
    C=MD.CV
    xi=C.XI4
    j=C.L_MINUS
    assert list(xi)==[-1,0,0,0]
    assert xi[j]==(C.G5*xi)[j]==0
    assert all((g*C.G5*xi)[j]==(C.G5*g*xi)[j]==0 for g in C.GAMMA)
    assert all((xi.T*C.C4*g*xi)[0]==0 for g in [*C.GAMMA,C.G5])
    # The purely barred part of the first defect term: free Lorentz index
    # on the derivative and one gaugino index. All remaining terms in this
    # row vanish because the rigid spinor has zero minus component.
    for g in C.GAMMA:
        row=sum(((g*h*xi)[j]*(xi.T*C.C4*h) for h in C.GAMMA),sp.zeros(1,4))
        assert row==sp.zeros(1,4)
    for g in C.GAMMA:
        assert C.G5*g+g*C.G5==sp.zeros(4)
    assert (C.G5*C.G5*xi)[j]==0

def main():
    verify_spin_row()
    src,mix=MD.delta0(),MD.mixing()
    output={}
    for order in (2,3):
        for row in range(4):
            end=np.zeros(4,dtype=complex)
            end[row]=-MD.g
            af=B.Vertex("gaugino_antifield_ghost",[
                B.Term([B.Slot("D","a"),B.Slot("c","b"),B.Slot("L","c")],end,
                    bilinears=[("c",2,[])],colour=[("a","b","c")],
                    name="antifield_ghost_gaugino")],1)
            ext=[("D",0,"C"),("L",1,"D")]
            extra=[()]
            if order==3:
                ext.append(("V",2,"E"))
                extra=[(MD.gaugino_gluon(),),(MD.ghost_gluon(),)]
            p,t={},{}
            for more in extra:
                for seq in itertools.permutations((af,mix)+more):
                    for result,engine,uses_taylor in [
                        (p,Parameters(len(ext),3-order),False),
                        (t,B.Engine(len(ext),3-order),True)]:
                        ring=ParamRing(MD.Model,engine)
                        if uses_taylor:
                            ring.evaluate=lambda *a: attach(ring,*a)
                        ring.run(src,seq,ext,order=order-1)
                        for key,val in collect(ring,ext).items():
                            result[tuple(v.name for v in seq),key]=val
            assert p==t
            expected={0:8 if order==2 else 24,1:0,2:0,3:0}[row]
            assert len(p)==expected
            output[f"g{order}_antifield_row_{row}"]={
              "nonzero_primitive_records":len(p),
              "graph_data":[{"label":key,"finite":str(v)} for key,v in p.items()]}
    print(json.dumps({"minus_row_defect_vertex_identically_zero":True,
        "taylor_and_parameter_graphwise_equal":True,"mixing":output},indent=2))

def attach(ring,terms,legs,lines,assign,ext,results):
    label=(tuple(t.name for t in terms),tuple(sorted((ext[j][0]+str(j),v) for (v,_),j in assign.items())))
    vals=ring.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
    B.Ring.evaluate(ring,terms,legs,lines,assign,ext,vals)

if __name__=="__main__":
    main()
