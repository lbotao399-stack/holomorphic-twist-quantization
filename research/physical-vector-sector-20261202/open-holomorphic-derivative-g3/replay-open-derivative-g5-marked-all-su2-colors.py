#!/usr/bin/env python3
"""Exact shared-contraction replay of the g^5 primitive at all SU(2) colors."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import permutations
from multiprocessing import Pool
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n.replace("-","_"),str(H/(n+".py"))).load_module()
P=load("replay-open-derivative-g4-complete-marked")
C=load("check-open-derivative-su2-outgoing-color-vectors")
from run_ff_derivative import ANGULAR_SCALE
SCALE=1024

@lru_cache(maxsize=8192)
def weights(k,points):
    # Vector entries are independent projections of a single invariant tensor.
    v=C.all_colors(k)[tuple(np.asarray(points).T-1)]
    v.flags.writeable=False
    return v

def ordered_color_network(terms,links,assign,externals):
    # Keep dummy names attached to the actual Wick incidences. The tensor
    # contraction makes the full dummy-permutation search unnecessary.
    slot={}
    for i,(a,b) in enumerate(links):
        slot[a]=slot[b]="e"+str(i)
    for (i,j),e in assign.items():slot[i,j]=externals[e][2]
    fs=[];ds=[]
    for i,t in enumerate(terms):
        local={v.col:slot[i,j] for j,v in enumerate(t.slots)}
        def rename(k):return local.get(k,(k+str(i) if k.startswith("_") else k))
        for q in t.colour:
            if q[0]=="d":ds.append(tuple(map(rename,q[1:])))
            else:fs.append(tuple(map(rename,q)))
    uf={}
    def root(x):
        while x in uf:x=uf[x]
        return x
    def dummy(x):return x.startswith(("e","_"))
    for a,b in ds:
        a,b=root(a),root(b)
        if a==b:continue
        if dummy(a):uf[a]=b
        else:uf[b]=a
    classes=defaultdict(list)
    for x in {k for q in fs+ds for k in q}:classes[root(x)].append(x)
    reps={};external_deltas=[]
    for a,ls in classes.items():
        external=sorted(x for x in ls if not dummy(x))
        v=external[0] if external else a
        reps.update((x,v) for x in ls)
        external_deltas.extend((v,y) for y in external[1:])
    Fs=tuple(sorted(tuple(reps[x] for x in q) for q in fs))
    if any(len(set(q))!=3 for q in Fs):return None
    return 1,(Fs,tuple(sorted(external_deltas)))

class VectorRing(P.Fast):
    leading=True
    def __init__(self,eng,pol,colors,points,method,raw_color,leading_only,partition):
        super().__init__(eng,pol,colors)
        self.points=points
        self.method=method
        self.raw_color=raw_color
        self.leading_only=leading_only
        i,n=partition
        assert 0<=i<n and 24%n==0
        self.exterior_orders=tuple(q for j,q in enumerate(permutations(range(1,5))) if j%n==i)
        self.active_color=None
        self.census=np.zeros(len(points),dtype=np.int64)
        self.re=np.zeros((2,len(points)),dtype=np.int64)
        self.im=self.re.copy()
        self.rational=[[S.S.Zero for _ in points] for h in range(2)]
        self.bound=0

    def colour(self,terms,lines,assign,ext):
        if self.active_color is not None:return self.active_color
        if self.raw_color:return ordered_color_network(terms,lines,assign,ext)
        return super().colour(terms,lines,assign,ext)

    def emit(self,ts,legs,ext,remaining):
        links=tuple(((i,legs[i][0 if i==0 else 1]),(i+1,legs[i+1][0]))
              for i in range(len(legs)-1))+(((len(legs)-1,legs[-1][1]),(0,legs[0][1])),)
        lf=next((v,j) for v,j,f in remaining if f=="L")
        vs=tuple((v,j) for v,j,f in remaining if f=="V")
        assert len(ext)==5
        for perm in self.exterior_orders:
            assign={lf:0}|dict(zip(vs,perm))
            subleading=any((v,j) in assign for v,t in enumerate(ts) for j in t.mom_slots)
            if self.leading_only and subleading:continue
            ck=self.color_key(tuple(ts),links,tuple(assign.items()),ext)
            if ck is None:continue
            weight=weights(ck[1],self.points)
            if not np.any(weight):continue
            self.census+=(weight!=0)
            if subleading:continue
            tt=tuple(self.packed(t,tuple(sorted((j,k) for (v,j),k in assign.items() if v==i and k)))
                 for i,t in enumerate(ts))
            ee=tuple((("L" if j==0 else "X"),j,k) for _,j,k in ext)
            tmp=defaultdict(lambda:defaultdict(dict))
            self.active_color=ck
            try:
                P.B.Ring.evaluate(self,tt,legs,links,assign,ee,tmp)
            finally:
                self.active_color=None
            for k,v in tmp.get(ck[1],{}).items():
                for h,x in v.items():
                    if h>1:continue
                    z=complex(x@self.pol[0])
                    if not z:continue
                    if self.method=="taylor":
                        assert not sum(k)
                        re,im=(z.real*SCALE,z.imag*SCALE)
                        assert re.is_integer() and im.is_integer(),(z,k)
                        self.bound+=int(max(abs(re),abs(im)))*int(max(np.abs(weight)))
                        assert self.bound<2**62
                        self.re[h]+=int(re)*weight
                        self.im[h]+=int(im)*weight
                    else:
                        m,k0,r=k
                        assert m==len(ts)
                        if sum(k0)+r+4<2*m:continue
                        zz=P.M.R.dyadic(z)*P.constant_simplex(m,k0,r)
                        if zz:
                            for i,a in enumerate(weight):
                                if a:self.rational[h][i]+=int(a)*zz

    def coefficients(self):
        if self.method=="taylor":
            return [[S.Rational(int(r),SCALE*ANGULAR_SCALE)+S.I*S.Rational(int(i),SCALE*ANGULAR_SCALE)
                    for r,i in zip(self.re[h],self.im[h])] for h in (0,1)]
        return [list(map(S.expand,q)) for q in self.rational]

def work(data):
    row,points,method,idx,reference,raw_color,leading_only,*splits=data
    partition=splits[0] if splits else (0,1)
    kind,src,names=row
    mom,pol,colors=P.settings(5)
    assert tuple(colors)==points[idx]
    ext=tuple((f,j,"CDEFG"[j]) for j,f in enumerate(("L","V","V","V","V")))
    verts={x.name:x for x in P.M.D.R.ORD}
    seq=tuple(verts[x] for x in names)
    eng=P.LeadingTaylor(mom,0) if method=="taylor" else P.LeadingSimplex(mom)
    o=VectorRing(eng,pol,colors,points,method,raw_color,leading_only,partition)
    o.run(P.M.source(kind,src),seq,ext,order=5)
    bar,hat=o.coefficients()
    vals=[S.expand(-2*a) for a in hat]
    if splits:
        result=[P.key(row),list(partition),list(map(str,bar)),list(map(str,vals)),list(map(int,o.census))]
        o.color_key.cache_clear()
        C.all_colors.cache_clear()
        return result
    assert not any(bar),(row,bar)
    assert vals[idx]==S.sympify(reference["finite"]),(row,vals[idx],reference)
    if not leading_only:assert int(o.census[idx])==reference["assignments"],(row,o.census[idx],reference)
    out=[P.key(row),[str(x) for x in vals],list(map(int,o.census))]
    o.color_key.cache_clear()
    C.all_colors.cache_clear()
    return out

def main():
    a=ArgumentParser()
    for n in ("basis","archive","out"):a.add_argument(n,type=Path)
    a.add_argument("--journal",type=Path,required=True)
    a.add_argument("--workers",type=int,default=1)
    a.add_argument("--only",action="append")
    a.add_argument("--method",choices=("taylor","simplex"),default="taylor")
    a.add_argument("--raw-color",action="store_true")
    a.add_argument("--leading-census",action="store_true",
                   help="Skip exterior derivatives before color contraction; record leading assignments only")
    a.add_argument("--typed-census",type=Path,
                   help="Skip word only when the independently counted species paths are all absent")
    b=a.parse_args()
    basis=json.loads(b.basis.read_text())["7"]
    reference=json.loads(b.archive.read_text())["ordered_rows"]
    points=tuple(map(tuple,basis["probes"]))
    idx=points.index(P.settings(5)[2])
    rows=[r for r in P.rows_for(5) if not b.only or P.key(r) in b.only]
    assert rows and all(P.key(r) in reference for r in rows)
    label={P.key(x) for x in rows}
    semantics="rank7-leading-v1"+("-network" if b.raw_color else "")+("-leading-census" if b.leading_census else "")
    census=None
    if b.typed_census:
        semantics+="-typed-"+sha256(b.typed_census.read_bytes()).hexdigest()
        census=json.loads(b.typed_census.read_text())["families"]
        assert set(reference)==set(census)
    sig=sha256(repr((points,rows,b.method,semantics)).encode()+b.archive.read_bytes()).hexdigest()
    done={}
    if b.journal.exists():
        for ln in b.journal.read_text().splitlines():
            s,r=json.loads(ln)
            assert s==sig and r[0] in label and r[0] not in done
            done[r[0]]=r
    if census is not None:
        zeros=[P.key(r) for r in rows if census[P.key(r)]==0 and P.key(r) not in done]
        if zeros:
            with b.journal.open("a",buffering=1) as f:
                for k in zeros:
                    assert reference[k]["assignments"]==0 and S.sympify(reference[k]["finite"])==0
                    r=[k,["0"]*len(points),[0]*len(points)]
                    done[k]=r
                    f.write(json.dumps([sig,r],separators=(",",":"))+"\n")
            print("Zero species paths",len(zeros),flush=True)
    batch=[r for r in rows if P.key(r) not in done]
    if census is not None:batch.sort(key=lambda r:(census[P.key(r)],P.key(r)))
    pending=[(row,points,b.method,idx,reference[P.key(row)],b.raw_color,b.leading_census) for row in batch]
    if pending:
        with Pool(b.workers) as pool,b.journal.open("a",buffering=1) as f:
            for row in pool.imap_unordered(work,pending,chunksize=1):
                assert row[0] not in done
                f.write(json.dumps([sig,row],separators=(",",":"))+"\n")
                done[row[0]]=row
                print(len(done),len(rows),row[0],row[1][idx],flush=True)
    assert done.keys()==label
    values=[S.expand(-sum(S.sympify(v[j]) for _,v,_ in done.values())/4) for j in range(len(points))]
    coefficient=S.Matrix([[S.sympify(z) for z in r] for r in basis["inverse"]])*S.Matrix(values)
    artifact={"method":b.method,"words":len(rows),"complete":len(rows)==len(reference),"fixed_probe_index":idx,
              "probe_values_literal":list(map(str,values)),"invariant_basis_coefficients_literal":list(map(str,coefficient)),
              "probes":points,"verified_fixed_probe_rows":len(rows),"census_scope":"leading only" if b.leading_census else "all typed nonzero color","rows":[done[k] for k in sorted(done)]}
    b.out.write_text(json.dumps(artifact,separators=(",",":"))+"\n")
    print(len(rows),str(values[idx]),list(map(str,coefficient)),flush=True)
if __name__=="__main__":main()
