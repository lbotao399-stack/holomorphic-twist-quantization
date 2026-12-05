"""Compute the finite four-leg BMHV bulk core and check its restoration."""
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

def collect(ring,fields="LUVW"):
    axes=[sp.symbols(prefix+"0:4") for prefix in fields]
    out={}
    for key,colours in ring.store.items():
        for colour,by_e in colours.items():
            assert all(not any(e) for e in by_e)
            data=by_e.get((0,)*(4*len(fields)),{})
            assert 0 not in data or np.max(np.abs(data[0]))<1e-12
            if 1 not in data:continue
            poly=sp.expand(sum(rational(-2*z)*sp.prod(x[i] for x,i in zip(axes,ix))
                        for ix,z in np.ndenumerate(data[1]) if abs(z)>1e-12))
            if poly:out[key,colour]=poly
    return out

def parity(p):
    return (-1)**sum(p[a]>p[b] for a in range(len(p)) for b in range(a+1,len(p)))

def main():
    from functools import lru_cache
    ext=[("L",0,"C"),("V",1,"D"),("V",2,"E"),("V",3,"G")]
    labels="CDEG"
    src=MD.delta0()
    ordinary=[MD.gaugino_gluon()]*3
    ring=ParamRing(MD.Model,Parameters(4,0))
    ring.run(src,ordinary,ext,order=3)
    parameter=collect(ring)
    taylor=ParamRing(MD.Model,B.Engine(4,0))
    taylor.evaluate=lambda *args: attach(taylor,*args)
    taylor.run(src,ordinary,ext,order=3)
    assert parameter==collect(taylor)
    assert len(parameter)==6
    orders=set()
    for ((names,attachment),(fs,ds)),poly in parameter.items():
        assert names==("D0_hat","gg_bar","gg_bar","gg_bar")
        assert attachment[0]==("L0",0)
        orders.add(tuple(j for _,j in attachment[1:]))
        from collections import Counter
        assert not ds and len(fs)==4 and all(len(set(t))==3 for t in fs)
        incidence=Counter(x for t in fs for x in t)
        assert all(incidence[x]==1 for x in labels)
        assert all(incidence[x]==2 for x in incidence if x not in labels)
        assert all(sum(x in labels for x in t)==1 for t in fs)
        reached=set(fs[0])
        for t in fs*4:
            if reached.intersection(t): reached.update(t)
        assert set(incidence)==reached
    assert len(orders)==6
    cv=MD.CV
    L,U,V,W=map(sp.Matrix,(sp.symbols("L0:4"),sp.symbols("U0:4"),sp.symbols("V0:4"),sp.symbols("W0:4")))
    R=sp.Matrix([sp.I*(cv.XI4.T*cv.C4*G*L)[0] for G in cv.GAMMA])
    vv=[R,U,V,W]
    # Tree variation of +1/4 F^2. All 24 attachments, including all
    # positions of the exterior spinor replacing one vector by R.
    tree=[((("x",labels[a],labels[b]),("x",labels[c],labels[d])),
           vv[a].dot(vv[c])*vv[b].dot(vv[d])/4)
           for a,b,c,d in itertools.permutations(range(4))]
    @lru_cache(None)
    def group(fs,ex):
        fixed=dict(zip(labels,ex))
        dummy=sorted({x for t in fs for x in t}-set(labels))
        def eps(t):
            return parity(t) if len(set(t))==3 else 0
        return sp.I**len(fs)*sum(sp.prod(eps([assignment[x] for x in t]) for t in fs)
                for z in itertools.product(range(3),repeat=len(dummy))
                for assignment in [fixed|dict(zip(dummy,z))])
    n=0
    monomials=0
    nonlocal_witness=False
    A,Bb=[sp.Matrix([m[0,a] for m in cv.SIG]) for a in range(2)]
    def X(k):
        return -(A.dot(k)*Bb-Bb.dot(k)*A)/2
    p,q,Z=map(sp.Matrix,(sp.symbols("p0:4"),sp.symbols("q0:4"),sp.symbols("Z0:4")))
    for ex in itertools.product(range(3),repeat=4):
        direct=sp.expand(sum(group(fs,ex)*poly for ((_,_),(fs,_)),poly in parameter.items()))
        classical=sp.expand(sum(group(fs,ex)*x for fs,x in tree))
        # Test in the real orthonormal adjoint basis with F=i*epsilon, C_adj=2.
        assert sp.expand(direct-sp.Rational(4,3)*classical)==0
        if direct:
            n+=1
            monomials+=len(sp.Add.make_args(direct))
            if not nonlocal_witness:
                subs=dict(zip(W,X(p)))
                source=2*X(q).dot(Z)
                loop=sp.expand(source*direct.subs(subs,simultaneous=True))
                tree_bridge=sp.expand(-sp.Rational(4,3)*source*classical.subs(subs,simultaneous=True))
                assert sp.expand(loop+tree_bridge)==0
                nonlocal_witness=sp.rem(loop,p.dot(p),p[0])!=0
    assert n==18 and nonlocal_witness
    def tad(a):
        return sp.Matrix(3,3,lambda i,j: group((("C","D","E"),),(a,int(i),int(j),0)))
    matrices=[tad(a) for a in range(3)]
    probes=[(0,0,1,1),(0,1,0,1),(0,1,1,0)]
    orders4=[(0,1,2,3),(0,1,3,2),(0,2,1,3)]
    basis=sp.Matrix([[(matrices[t[o[0]]]*matrices[t[o[1]]]*matrices[t[o[2]]]*matrices[t[o[3]]]).trace()
                           for o in orders4] for t in probes])
    assert basis.det()!=0
    # The only other three-leg pure-field possibility at rigid degree one.
    tri=ParamRing(MD.Model,Parameters(3,0))
    tri.run(src,ordinary[:2],[("L",0,"C"),("L",1,"D"),("L",2,"E")],order=2)
    triple=collect(tri,"LMN")
    for ex in itertools.product(range(3),repeat=3):
        assert sp.expand(sum(group(fs,ex+(0,))*x for ((_,_),(fs,ds)),x in triple.items()))==0
        assert all(not ds and len(fs)==3 for ((_,_),(fs,ds)) in triple)
    receipt={"ordered_records":len(parameter),"ordinary_poles":0,"distinct_vector_orders":len(orders),
        "color_projections":81,"nonzero_color_projections":n,"nonzero_cartesian_monomials":monomials,
        "adjoint_trace_probe_matrix":[[int(x) for x in row] for row in basis.tolist()],
        "adjoint_trace_probe_determinant":int(basis.det()),
        "loop_coefficient_over_Cadj_and_quartic_variation":"2/3",
        "taylor_and_parameter_agree":True,"nonzero_bridge_remainder_modulo_denominator":nonlocal_witness,
        "three_gaugino_raw_records":len(triple),"three_gaugino_colour_summed_zero":True}
    print(json.dumps(receipt,indent=2))

def attach(ring,terms,legs,lines,assign,ext,results):
    label=(tuple(t.name for t in terms),tuple(sorted((ext[j][0]+str(j),v) for (v,_),j in assign.items())))
    vals=ring.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
    B.Ring.evaluate(ring,terms,legs,lines,assign,ext,vals)

if __name__=="__main__":
    main()
