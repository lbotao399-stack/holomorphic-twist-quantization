#!/usr/bin/env python3
"""Complete three-factor, order-three source packet by two integral routes."""
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from math import fsum
from pathlib import Path
import argparse,json
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
L=load("check-open-derivative-g5-ordinary-gluino-pair-lower")
A=load("fast-open-derivative-g5-mixed-upper-laurent")
P=load("check-open-derivative-g5-ordinary-vector-pentagon-parameter")
A.install()
F=A.F

def main():
    a=argparse.ArgumentParser()
    a.add_argument("journal",type=Path);a.add_argument("dest",type=Path)
    z=a.parse_args()
    bb=z.journal.read_bytes()
    if not bb.endswith(b'\n'):bb=bb[:bb.rfind(b'\n')+1]
    jobs={}
    raw={}
    for line in bb.splitlines():
        _,r=json.loads(line)
        if r[2]!=3:continue
        o,f,p,w,h,sites,rows=r
        assert w=="ff"
        k=(o,f,p,w,h)
        assert k not in jobs
        jobs[k]=r
        for q,entries in rows:
            q=tuple(map(tuple,q))
            assert f.endswith("/connection") and len(q)==3
            L.check_route(q)
            n={tuple(e):L.J.parts(v) for e,j,k,v in entries if not (j or k)}
            assert len(n)==len(entries)
            assert max(map(sum,n))<=1
            raw[f,q]=n
    assert set(jobs)=={k for k in L.checklist() if k[2]==3},len(jobs)
    byslot=defaultdict(list)
    for f,q in sorted(raw):
        n=raw[f,q]
        r,p=L.J.orient(q,n)
        assert raw[f,r]==p
        terms=tuple((e,S.Rational(x.numerator,x.denominator)+S.I*S.Rational(y.numerator,y.denominator))
                    for e,(x,y) in sorted(n.items()))
        pole,finite=F.reduce(q,terms)
        assert not pole and not finite.coeff(F.LOG)
        p,q1=P.simplex(q,{e:complex(v) for e,v in terms},22)
        fq={s:F.MASTER[s] for s in finite.free_symbols}
        v=complex(finite.subs(dict.fromkeys(fq,0)))+sum(complex(finite.coeff(s))*P.scalar(tuple(map(tuple,r)),28) for s,r in fq.items())
        assert abs(v-q1)<1e-9 and abs(p)<1e-12,(f,q,q1,v)
        byslot[f].append({"route":q,"exact_signed_finite":str(finite),"exact_masters":{s.name:r for s,r in fq.items()},
                         "reduced_signed":str(v),"direct_signed":str(q1),"difference":abs(v-q1)})
    direct=[complex(x["direct_signed"]) for rows in byslot.values() for x in rows]
    numeric=[complex(x["reduced_signed"]) for rows in byslot.values() for x in rows]
    def add(u):return complex(fsum(x.real for x in u),fsum(x.imag for x in u))
    overall=add(numeric)
    d={"journal_prefix_sha256":sha256(bb).hexdigest(),"jobs":len(jobs),"nonzero_routes":len(raw),
       "rows":dict(byslot),"literal_sum":str(-overall/4),"literal_crosscheck":abs(add(direct)-overall)/4}
    z.dest.write_text(json.dumps(d,indent=1)+'\n')
    print({k:v for k,v in d.items() if k!="rows"},flush=True)

if __name__=="__main__":main()
