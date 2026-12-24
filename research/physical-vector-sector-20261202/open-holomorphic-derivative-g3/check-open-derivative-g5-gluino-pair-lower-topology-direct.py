#!/usr/bin/env python3
"""Compare complete lower topology groups to independent no-pinch simplex integration."""
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import fsum,lcm
from pathlib import Path
import argparse,json
from multiprocessing import Pool
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load("check-open-derivative-g5-ordinary-gluino-pair-lower")
A=load("fast-open-derivative-g5-mixed-upper-laurent")
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")
A.install()
F=A.F
RADIAL=None

def calc(t):
    r,d,num,orders=t
    pol={tuple(e):(S.Integer(x)+S.I*S.Integer(y))/d for e,x,y in num}
    a,f=F.reduce(r,tuple(sorted(pol.items())))
    assert not a and not f.coeff(F.LOG)
    reps={s:F.MASTER[s] for s in f.free_symbols}
    v=[complex(f.subs(dict.fromkeys(reps,0))),*(complex(f.coeff(s))*P.scalar(tuple(map(tuple,q)),30) for s,q in reps.items())]
    reduced=complex(fsum(z.real for z in v),fsum(z.imag for z in v))
    inp={e:complex(z) for e,z in pol.items()}
    values=[]
    for order in orders:
        pole,xi=RADIAL.rule(P,r,inp,order,radial=True) if RADIAL else P.simplex(r,inp,order)
        assert abs(pole)<1e-12
        values.append(xi)
    return r,str(f),{str(s):q for s,q in reps.items()},reduced,values

def main():
    a=argparse.ArgumentParser()
    a.add_argument("journal",type=Path);a.add_argument("dest",type=Path)
    a.add_argument("--factors",type=int,choices=(4,5),default=4)
    a.add_argument("--orders",type=int,nargs='+',default=(12,18,24))
    a.add_argument("--workers",type=int,default=4)
    a.add_argument("--radial",action="store_true",help="Use the two-largest-coordinate compiled radial quadrature")
    a.add_argument("--resume",type=Path,help="Persistent journal for completed canonical geometries")
    x=a.parse_args()
    global RADIAL
    if x.radial:
        RADIAL=load("finite-ordinary-simplex-sector")
        RADIAL.library()
    keys={k for k in L.checklist() if len(k[3])+1==x.factors}
    b=x.journal.read_bytes()
    if not b.endswith(b'\n'):b=b[:b.rfind(b'\n')+1]
    rows={tuple(r[:5]):r for line in b.splitlines() for _,r in [json.loads(line)] if tuple(r[:5]) in keys}
    if set(rows)!=keys:raise RuntimeError(("topology incomplete",len(rows),len(keys)))
    den=1
    raw={}
    for k,row in rows.items():
        for r,ts in row[6]:
            r=tuple(map(tuple,r))
            L.check_route(r)
            n={tuple(e):L.J.parts(z) for e,h,t,z in ts if h==t==0}
            assert len(n)==len(ts) and max(map(sum,n))<=2*len(r)-5
            den=lcm(den,*(z.denominator for pair in n.values() for z in pair))
            raw[k,r]=n
    inp={"denominator":den,"groups":[]}
    for (k,r),q in sorted(raw.items()):
        m,n=L.J.orient(r,q)
        rev=(*k[:3],k[3][::-1],k[4])
        assert raw[rev,m]==n
        terms=[[e,int(den*a),int(den*b)] for e,(a,b) in sorted(q.items())]
        inp["groups"].append(["gluino-pair",0,r,terms])
    _,g=L.G.produce(inp)
    print('factors',x.factors,'jobs',len(rows),'routes',len(raw),'canonical',len(g),flush=True)
    tasks=[(tuple(map(tuple,r)),d,ps,tuple(x.orders)) for _,r,d,ps in g]
    order=[row[0] for row in tasks]
    assert len(set(order))==len(order)
    signature=sha256(repr(("compiled-two-largest",tasks) if x.radial else tasks).encode()).hexdigest()
    seen={}
    if x.resume is not None and x.resume.exists():
        with x.resume.open('rb+') as f:
            old=f.read()
            if old and not old.endswith(b'\n'):
                # An interrupted final write cannot identify a completed row.
                old=old[:old.rfind(b'\n')+1]
                f.truncate(len(old))
            for line in old.splitlines():
                sig,rr,expr,rep,reduced,values=json.loads(line)
                route=tuple(map(tuple,rr))
                assert sig==signature and route in order and route not in seen
                assert len(values)==len(x.orders)
                seen[route]=(route,expr,rep,complex(reduced),list(map(complex,values)))
    pending=[task for task in tasks if task[0] not in seen]
    print('journal completed',len(seen),'remaining',len(pending),flush=True)
    if pending:
        fh=x.resume.open('a',buffering=1) if x.resume is not None else None
        try:
            with Pool(x.workers) as pool:
                for route,expr,rep,reduced,values in pool.imap_unordered(calc,pending,chunksize=1):
                    assert route not in seen
                    if fh is not None:
                        fh.write(json.dumps([signature,route,expr,rep,str(reduced),list(map(str,values))],separators=(',',':'))+'\n')
                    seen[route]=(route,expr,rep,reduced,values)
                    print('direct geometry',len(seen),'of',len(order),flush=True)
        finally:
            if fh is not None:fh.close()
    ret=[seen[r] for r in order]
    def add(y):return complex(fsum(z.real for z in y),fsum(z.imag for z in y))
    m=add([mr for r,f,rep,mr,v in ret])
    co=[]
    for i,order in enumerate(x.orders):
        dd=add([v[i] for r,f,rep,mr,v in ret])
        co.append({"order":order,"literal_direct":str(-dd/4),"absolute_difference":abs(m-dd)/4})
    assert co[-1]["absolute_difference"]<1e-7,co[-1]
    d={"journal_prefix_sha256":sha256(b).hexdigest(),"factors":x.factors,"rule":"two-largest-coordinate radial" if x.radial else "fully ordered coordinates","jobs":len(rows),
       "ordered_reversal_checks":len(raw),"canonical_groups":len(g),"literal_reduced":str(-m/4),
       "comparisons":co,"rows":[[r,f,p] for r,f,p,mr,v in ret]}
    x.dest.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print({k:v for k,v in d.items() if k!='rows'},flush=True)
if __name__=='__main__':main()
