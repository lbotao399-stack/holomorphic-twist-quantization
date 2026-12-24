#!/usr/bin/env python3
"""Complete order-three source/three-vertex mixed packet at fixed g5 probe."""
from collections import Counter,defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import fsum,lcm
from multiprocessing import Pool
import argparse,json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load("replay-open-derivative-g5-ordinary-mixed-lower")
J=load("check-open-derivative-g5-mixed-lower-integer")
G=load("group-open-derivative-g5-mixed-upper-integer")
A=load("fast-open-derivative-g5-mixed-upper-laurent")
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")
A.install()
F=A.F

def main():
    p=argparse.ArgumentParser()
    p.add_argument("dest",type=Path)
    p.add_argument("--workers",type=int,default=3)
    a=p.parse_args()
    m,v,_=L.X.P.R.settings(5)
    jobs=sorted((o,c,j,h,w) for o,c,j,h,w in L.jobs(5,"barred")
                if L.source_power(o,w.split("/")[0])==3
                and (c!="antighost" or m[j]@v[j]))
    assert len(jobs)==84 and sum(L.admissible(o,c,w) for o,c,j,_,w in jobs)==28
    with Pool(a.workers) as pool:
        rr=pool.map(L.do_job,jobs,chunksize=1)
    td={}
    den=1
    for ch,j,w,_,n,rs in rr:
        for r,ts in rs:
            assert n
            g={tuple(e):J.J.parts(z) for e,u,t,z in ts if u==t==0}
            assert len(g)==len(ts)
            den=lcm(den,*(c.denominator for ab in g.values() for c in ab))
            td[ch,j,w,tuple(map(tuple,r))]=g
    integers={k:{e:tuple(int(den*x) for x in ab) for e,ab in f.items()} for k,f in td.items()}
    for (ch,j,w,r),f in integers.items():
        seq,src=w.split('/')
        q,g=J.J.orient(r,f)
        assert integers[ch,j,seq[::-1]+'/'+src,q]==g
        J.check(r,f,ch)
    d={"denominator":den,"groups":[[ch,j,r,[[e,a,b] for e,(a,b) in sorted(g.items())]]
                                  for (ch,j,w,r),g in sorted(integers.items())]}
    _,groups=G.produce(d)
    counts=Counter()
    expr=defaultdict(lambda:S.S.Zero)
    for ch,r,den,g in groups:
        r=tuple(map(tuple,r))
        pole,finite=F.reduce(r,[(tuple(e),(S.Integer(x)+S.I*S.Integer(y))/den) for e,x,y in g])
        assert not pole and not finite.coeff(F.LOG)
        counts[ch]+=1
        expr[ch]+=finite
    numeric=[]
    for ch,ff in sorted(expr.items()):
        f=S.expand(ff)
        rep={k.name:F.MASTER[k] for k in f.free_symbols}
        def ev(n):
            rr=[complex(f.subs({k:0 for k in f.free_symbols}))]
            rr.extend(complex(f.coeff(k))*P.scalar(tuple(map(tuple,rep[k.name])),n) for k in f.free_symbols)
            return complex(fsum(x.real for x in rr),fsum(x.imag for x in rr))
        x,y=ev(24),ev(36)
        assert abs(x-y)<1e-8,(ch,x,y)
        numeric.append({"channel":ch,"pole":"0","signed_finite":str(f),"masters":rep,
                        "canonical_geometries":counts[ch],"signed_numeric":str(y),
                        "literal_numeric":str(-y/4),"mesh_change":abs(x-y)})
    a.dest.write_text(json.dumps({"typed_jobs":len(rr),"ordered_soft_reversal_checks":len(integers),
                   "full_channels":numeric,"raw":rr},separators=(",",":"))+"\n")
    print(numeric,flush=True)

if __name__=="__main__":main()
