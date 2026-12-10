#!/usr/bin/env python3
"""Independent sectorized doubled-simplex integration, by complete lower channel."""
import argparse,json
from collections import defaultdict,Counter
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
from math import lcm,fsum
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
J=load("check-open-derivative-g5-mixed-lower-integer")
G=load("group-open-derivative-g5-mixed-upper-integer")
P=load("check-open-derivative-g5-ordinary-mixed-lower-parameter")

def prep(path,ch):
    b=path.read_bytes()
    if not b.endswith(b"\n"):b=b[:b.rfind(b"\n")+1]
    mom,pol,_=J.L.X.P.R.settings(5)
    expected={(ch,j,w,"barred") for j in range(1,5) if ch!="antighost" or mom[j]@pol[j]
              for w in J.expected_words(ch)}
    rows=[r for line in b.splitlines() for _,r in [json.loads(line)] if r[0]==ch]
    assert len(rows)==len(expected) and expected=={tuple(r[:4]) for r in rows}
    parsed=defaultdict(dict)
    den=1
    for c,j,w,h,_,rr in rows:
        for r,ts in rr:
            r=tuple(map(tuple,r))
            assert J.geom(r)==(1,len(r)-1)
            for e,hr,t,z in ts:
                assert hr==t==0
                a,bv=J.J.parts(z)
                den=lcm(den,a.denominator,bv.denominator)
                J.J.collect(parsed[c,j,r],tuple(e),a,bv)
    inp={"denominator":den,"groups":[[ch,j,r,[[e,int(a*den),int(b*den)] for e,(a,b) in f.items()]]
                                     for (ch,j,r),f in sorted(parsed.items()) if f]}
    canonical=G.rows(inp)
    return sha256(b).hexdigest(),[(r,den,tuple(sorted(g.items()))) for (ch,r),g in sorted(canonical.items()) if g]

def compute(job):
    (r,den,g),orders=job
    z=[(e,(S.Integer(a)+S.I*S.Integer(b))/den) for e,(a,b) in g]
    vals=[]
    for n in orders:
        v=P.simplex(r,z,n)
        vals.append((v.real,v.imag))
    return r,vals

def main():
    a=argparse.ArgumentParser()
    for f in ("wick_journal","quadrature_journal","dest"):a.add_argument(f,type=Path)
    a.add_argument("--channel",choices=("antighost","vector-antifield"),required=True)
    a.add_argument("--orders",nargs="+",type=int,default=(9,15,21))
    a.add_argument("--workers",type=int,default=5)
    a.add_argument("--limit",type=int)
    p=a.parse_args()
    prefix,routes=prep(p.wick_journal,p.channel)
    # Bind to the full channel's canonical data, not the changing other-channel prefix.
    sig=sha256(repr((p.channel,p.orders,routes)).encode()).hexdigest()
    seen={}
    if p.quadrature_journal.exists():
        for line in p.quadrature_journal.read_text().splitlines():
            h,r,x=json.loads(line)
            r=tuple(map(tuple,r))
            assert h==sig and r not in seen
            seen[r]=x
    pending=[(row,p.orders) for row in routes if row[0] not in seen]
    print(p.channel,"canonical doubled factors",len(routes),"pending",len(pending),flush=True)
    if pending:
        with Pool(p.workers) as pool,p.quadrature_journal.open("a",buffering=1) as fp:
            for r,x in pool.imap_unordered(compute,pending[:p.limit]):
                seen[r]=x
                fp.write(json.dumps([sig,r,x],separators=(",",":"))+"\n")
                if len(seen)%10==0:print("done",len(seen),flush=True)
    if len(routes)!=len(seen):return
    values=[]
    for i,n in enumerate(p.orders):
        vals=[x[i] for _,x in sorted(seen.items())]
        v=complex(fsum(a for a,b in vals),fsum(b for a,b in vals))
        values.append({"order":n,"signed":str(v),"literal":str(-v/4)})
    d={"channel":p.channel,"wick_prefix_sha256":prefix,"canonical_input_sha256":sig,
       "factor_counts":dict(Counter(len(r) for r in seen)),"mesh_values":values}
    p.dest.write_text(json.dumps(d,indent=1)+"\n")
    print(d,flush=True)

if __name__=="__main__":main()
