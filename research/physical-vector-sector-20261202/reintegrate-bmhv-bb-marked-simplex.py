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

order=int(sys.argv[2])
target=Path(sys.argv[3])
alternate="--alt" in sys.argv[4:]
if "--independent-hat" in sys.argv[4:]:
    from importlib.util import spec_from_file_location,module_from_spec
    spec=spec_from_file_location("hat_audit",Path(__file__).with_name("audit-bmhv-bb-g4-hat-clifford.py"))
    hat_audit=module_from_spec(spec)
    spec.loader.exec_module(hat_audit)
    def independent_hats(words,flags,labels,pairs):
        ordered,n=hat_audit.index_quotient(words,labels+pairs)
        return hat_audit.independent(ordered,n)
    B.hat_value=independent_hats
assert order in (2,3,4)

def rational(n):
    z=complex(n)
    qs=[Fraction(x).limit_denominator(24576) for x in (z.real,z.imag)]
    assert all(abs(float(q)-x)<1e-9 for q,x in zip(qs,(z.real,z.imag))),z
    return sp.Rational(qs[0].numerator,qs[0].denominator)+sp.I*sp.Rational(qs[1].numerator,qs[1].denominator)

sig=np.array([np.array(x.tolist(),dtype=complex) for x in MD.CV.SIG]).reshape(4,4).T
spin=np.linalg.inv(sig)
assert np.array_equal(2*spin,np.round(2*spin))
def parts(j,f):
    stem={"V":("Vp","Vm"),"p":("pp","pm")}[f]
    return sp.symbols(f"{stem[0]}{j}_0 {stem[0]}{j}_1 {stem[1]}{j}_0 {stem[1]}{j}_1")
def cartesian(j,f):
    entries=parts(j,f)
    return [sum(rational(spin[a,b])*entries[b] for b in range(4)) for a in range(4)]

def to_polys(store,ext):
    mom=sum([cartesian(j,"p") for j in range(len(ext))],[])
    axes=[sp.symbols(f"Lp{j} Lm{j} Lb{j}_0 Lb{j}_1") if f=="L" else cartesian(j,"V")
          for j,(f,_,_) in enumerate(ext)]
    out={}
    for (ns,loc),by_colour in store.items():
        for colour,by_e in by_colour.items():
            residue=0
            for e,by_hat in by_e.items():
                if 0 in by_hat and np.max(np.abs(by_hat[0]))>1e-12:
                    raise ValueError("nonzero ordinary pole of a marked evanescent insertion")
                if 1 not in by_hat: continue
                arr=by_hat[1]
                p=sp.prod(x**k for x,k in zip(mom,e))
                for ix in np.ndindex(arr.shape):
                    z=arr[ix]
                    if abs(z)>1e-12:
                        residue+=rational(-2*z)*p*sp.prod(x[i] for x,i in zip(axes,ix))
            residue=sp.expand(residue)
            if residue:
                key=",".join(ns)+" :: "+str(loc)
                out.setdefault(key,{})[json.dumps(colour)]={"fin":str(residue),"pole":"0"}
    return out

nodes={
  1:[((1,),1)],
  2:[((0,1),1/6),((1,0),1/6),((.5,.5),2/3)],
  3:[(x,1/3) for x in sorted(set(itertools.permutations((2/3,1/6,1/6))))],
}

if alternate:
    nodes[2]=[((0,1),1/18),((1,0),1/18),((.25,.75),4/9),((.75,.25),4/9)]
    nodes[3]=[(a,1/12) for a in [(1,0,0),(0,1,0),(0,0,1)]]+[((1/3,)*3,3/4)]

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

class ZeroDegreeRing(ParamRing):
    """At zero exterior degree a relabeling only permutes the output axes."""
    def __init__(self,model,engine):
        super().__init__(model,engine)
        self._neutral=False
        self._last=None
        self._prime=None
    def colour(self,*xs):
        if self._neutral:
            return 1,((),())
        return super().colour(*xs)
    def evaluate(self,terms,legs,lines,assign,ext,results):
        key=(terms,legs)
        if self._last!=key:
            ordered=sorted(assign,key=lambda s:(terms[s[0]].slots[s[1]].f!="L",s))
            self._ordered=ordered
            self._last=key
            self.store0,self.store=self.store,{}
            self._neutral=True
            try:
                super().evaluate(terms,legs,lines,dict(zip(ordered,range(len(ext)))),ext,results)
                self._prime=next(iter(self.store.values()),{}).get(((),()),{})
            finally:
                self.store=self.store0
                self._neutral=False
        if not self._prime:return
        colour=self.colour(terms,lines,assign,ext)
        if colour is None:return
        sign,ck=colour
        label=(tuple(t.name for t in terms),tuple(sorted((ext[i][0]+str(i),v) for (v,s),i in assign.items())))
        acc=self.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
        permutation=np.argsort([assign[slot] for slot in self._ordered])
        for e, by_h in self._prime.items():
            assert not any(e)
            for h,v in by_h.items():
                d=acc[ck][e]
                d[h]=d.get(h,0)+sign*np.transpose(v,permutation)

def main():
    def vertex(name,*terms):
        return B.Vertex(name,[t for x in terms for t in x.terms],0)
    operators={"E":vertex("E_ff",MD.product(MD.E_f("A"),MD.f_part("B"),"x"),
                           MD.product(MD.f_part("A"),MD.E_f("B"),"y")),
               "O":MD.product(MD.f_part("A"),MD.f_part("B"),"ff")}
    g4=-0.25*MD.g**2
    d=np.eye(4)
    colour=[("_x","a","b"),("_x","c","d")]
    def vs(hat_positions,label):
        return [B.Slot("V",x,i in hat_positions,label if i in hat_positions else None)
                for i,x in enumerate("abcd")]
    quartic=B.Vertex("4g",[
        B.Term(vs((),None),g4*np.einsum("mr,ns->mnrs",d,d),colour=colour,name="4g_bb"),
        B.Term(vs((0,2),"m"),g4*d,colour=colour,name="4g_hb"),
        B.Term(vs((1,3),"n"),g4*d,colour=colour,name="4g_bh")],2)
    bulk=[MD.gaugino_gluon(),MD.three_gluon(),MD.ghost_gluon(),quartic]
    def seqs(n,extra=None):
        for l in range(n+1):
            for vs in itertools.product(bulk,repeat=l):
                if extra is None:yield vs
                else:
                    for i in range(l+1):
                        yield vs[:i]+(extra,)+vs[i:]
    ext=[("L",0,"C")]+[("V",j,"DEG"[j-1]) for j in range(1,order)]
    emax=4-order
    lead="g2_LV" if order==2 else "g3_LVV" if order==3 else "g4_LVVV"
    results={}
    for name,key,seqs in [(lead,"E",seqs(order)),(lead+"_D0","O",seqs(order-1,extra=MD.delta0()))]:
        result={}
        for seq in seqs:
            if sum(v.order for v in seq)>order:continue
            ring=(ZeroDegreeRing if order==4 else ParamRing)(MD.Model,Parameters(order,emax))
            ring.run(operators[key],seq,ext,order=order)
            cached=to_polys(ring.store,ext)
            if order==4 and cached:
                print("sequence","|".join(v.name for v in seq),len(cached),flush=True)
            for lab,val in cached.items():
                result["|".join(v.name for v in seq)+" :: "+lab]=val
        results[name]=result
        print(name,len(result),flush=True)
    temp=target.with_suffix(".tmp")
    temp.write_text(json.dumps(results,indent=1)+"\n")
    temp.replace(target)
if __name__=="__main__":
    main()
