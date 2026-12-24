#!/usr/bin/env python3
"""Direct g^4 upper source diagrams for an off-shell mixed ghost-antifield probe."""
import argparse
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from itertools import product
from math import prod
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
T=load("check-bb-g3-ordinary-mixed-ghost-antifield-upper")
G=load("check-bb-g4-ordinary-gluino-pair")
Q=T.U
B,L,F=G.B,G.L,G.F
P=((1,0,2,0),(0,1,0,0),(1,-1,1,0),(0,1,0,4))
V=((1,0,0,0),(0,1,0,0))
PROBE=1
COL=G.C.PROBES[4][PROBE]
BASE=H/"out/g4-mixed-ordinary-upper"
MODES=("longitudinal","rigid_vector_antifield","rigid_gluino_2","rigid_gluino_3",
       "euler_vector_antifield_2","euler_vector_antifield_3","antighost_2","antighost_3")


def setups():
    p,q,r,s=map(np.array,P)
    v,w=map(np.array,V)
    zero=np.zeros(4)
    a=np.array(list(map(complex,Q.W.Q.V.curvature_row(q,1))))
    yield MODES[0],"VDV",("V","D","V","V"),(1j*p,zero,v,w),1
    yield MODES[1],"cVdV",("c","Vd","V","V"),(zero,a,v,w),1
    for slot,mom,pol in ((2,r,v),(3,s,w)):
        for name,kind,replacement,project,phase in (
             ("rigid_gluino","cDL","L",G.vertices(mom,pol),1),
             ("euler_vector_antifield","cDVd","Vd",pol,-np.dot(mom,mom)),
             ("antighost","cDcb","cb",zero,-1j*np.dot(mom,pol))):
            fs=["c","D","V","V"]
            fs[slot]=replacement
            pp=[zero,zero,v,w]
            pp[slot]=project
            yield f"{name}_{slot}",kind,tuple(fs),tuple(pp),phase


class MixedRing(G.Two):
    def spin(self,a,ext,projected):
        for field,j,_ in ext:
            if field=="L" or (not projected and field in ("V","Vd")):
                if not np.ndim(a):
                    assert not a
                    return a
                a=np.tensordot(a,self.pol[j],axes=(0,0))
        assert not np.ndim(a)
        return a


def wick(name):
    N,K,fields,pol,phase=next(x for x in setups() if x[0]==name)
    ext=[(f,j,"CDEG"[j]) for j,f in enumerate(fields)]
    mom=np.array(P)
    raw=defaultdict(G.T.empty)
    local=defaultdict(lambda:[S.S.Zero,S.S.Zero])
    count=defaultdict(Counter)
    for mode,src,seq in T.enumerate_packets(K,4):
        if name=="longitudinal":
            # Every exterior dynamical leg here is a vector. A ghost- or
            # gluino-vector vertex would need both matter slots on-cycle
            # and cannot meet a vector on the cycle. Such a matter sector
            # is disconnected from a two-curvature source even with mixing.
            if mode=="gauge_mixing" or any(v.name not in ("3g","4g","rigid_curvature") for v in seq):
                continue
        # Filter only actual source-term valence, allowing all vertex variants.
        src=B.Vertex(src.name,[t for t in src.terms if any(
            len(t.slots)-2+sum(len(x.slots)-2 for x in ts)==4
            for ts in product(*(v.terms for v in seq)))],0)
        if not src.terms:
            continue
        for islocal in (True,False):
            sv,vs=(src,seq) if islocal else (T.barred(src),tuple(map(T.barred,seq)))
            if not sv.terms or not all(x.terms for x in vs):
                continue
            y=MixedRing(mom,pol,ext,PROBE,islocal)
            y.run(sv,vs,ext,order=4)
            count[mode]["local_wick" if islocal else "barred_wick"]+=y.sites
            count[mode]["tensor_replays"]+=y.check
            if islocal:
                local[mode][0]+=L.num(y.pole*phase)
                local[mode][1]+=L.num(y.hatfin*phase)
            else:
                for rt,a in y.rows.items():
                    for m,z in a.items():
                        raw[mode][rt][m]+=z*phase
    packet={"momenta":P,"vector_polarizations":V,"colors":COL,
            "source_partner":name,"marked_used_as_input":False,
            "modes":{k:{"local_pole_explicit_hat":list(map(str,local[k])),
                        "wick":dict(c),"routed_numerators":G.exact_raw(raw[k])}
                     for k,c in sorted(count.items()) if c["local_wick"] or c["barred_wick"]}}
    BASE.mkdir(exist_ok=True)
    (BASE/f"{name}.wick.json").write_text(json.dumps(packet,separators=(",",":"))+"\n")
    print(name,[(k,len(v["routed_numerators"]),v["local_pole_explicit_hat"],v["wick"])
                 for k,v in packet["modes"].items()],flush=True)


def integrate(name):
    body=(BASE/f"{name}.wick.json").read_bytes()
    digest=sha256(body).hexdigest()
    data=json.loads(body)
    output={}
    for mode,row in data.pop("modes").items():
        pole=finite=S.S.Zero
        shapes=Counter()
        routes=row["routed_numerators"]
        dest=BASE/f"{name}.{mode}.routes.jsonl"
        prior=list(map(json.loads,dest.read_text().splitlines())) if dest.exists() else []
        if prior:
            assert prior.pop(0)==digest,(dest,"Wick journal does not match its input")
        else:
            dest.write_text(json.dumps(digest)+"\n")
        assert len(prior)<=len(routes)
        repeated=0
        with dest.open("a",buffering=1) as journal:
            for i,(rt,terms) in enumerate(routes):
                freqs=Counter(map(tuple,rt))
                doubled=[z for z,n in freqs.items() if n>1]
                if doubled:
                    assert len(doubled)==1 and freqs[doubled[0]]==2
                    soft=tuple(-v for v in doubled[0])
                    assert sum(S.sympify(c)*prod(v**e for v,e in zip(soft,k)) for k,c in terms)==0
                    repeated+=1
                if i<len(prior):
                    r,x,y=prior[i]
                    assert r==rt
                    a,b=S.sympify(x),S.sympify(y)
                else:
                    a,b=F.reduce(tuple(map(tuple,rt)),[(tuple(k),z) for k,z in terms])
                    journal.write(json.dumps([rt,str(a),str(b)])+"\n")
                pole+=a;finite+=b
                shapes[len(set(map(tuple,rt)))]+=1
        pole,finite=map(S.expand,(pole,finite))
        lp,hat=map(S.sympify,row["local_pole_explicit_hat"])
        assert pole==lp==finite.coeff(F.LOG),(name,mode,pole,lp)
        output[mode]={"pole_barred_finite_hat":list(map(str,(pole,finite,hat))),
                      "routes_by_distinct_denominators":dict(shapes),"wick":row["wick"],
                      "soft_convergent_repeated_routes":repeated}
        print(name,mode,pole,hat,dict(shapes),flush=True)
    (BASE/f"{name}.result.json").write_text(json.dumps(data|{"modes":output},indent=2)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--stage",choices=("wick","reduce","both"),default="both")
    cli.add_argument("--name",nargs="+",choices=MODES,default=MODES)
    cli.add_argument("--output",type=Path)
    a=cli.parse_args()
    if a.output is not None:BASE=a.output
    for name in a.name:
        if a.stage in ("both","wick"):wick(name)
        if a.stage in ("both","reduce"):integrate(name)
