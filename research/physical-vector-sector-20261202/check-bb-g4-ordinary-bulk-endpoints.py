#!/usr/bin/env python3
"""Compute the ordinary bulk half of the endpoint g4 Ward boxes."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
U=SourceFileLoader("upper",str(d/"check-bb-g4-ordinary-remaining-upper.py")).load_module()
Q=SourceFileLoader("boxes",str(d/"check-bb-g3-ordinary-box-cut.py")).load_module()
C,T,G,B,L,M,F=U.C,U.T,U.G,U.B,U.L,U.M,U.F
ZERO=(0,0,0,0)
Z=S.Integer(0)

class Bulk(T.Ring):
    def __init__(self,mom,pol,ext,probe,boxes_only):
        super().__init__(mom,pol,ext,"bulk",probe)
        self.n=len(mom)
        self.boxes_only=boxes_only

    def projected_value(self,z,ext,slow=False):
        for f,j,_ in ext:
            if f=="L" or slow and f in ("V","Vd"):
                if not np.ndim(z):
                    assert not z
                    return z
                z=np.tensordot(z,self.pol[j],axes=(0,0))
        assert not np.ndim(z)
        return z

    def evaluate(self,terms,legs,lines,assign,ext,res):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        key=ck[1]
        if key not in self.colors:self.colors[key]=C.weights(key,self.n)[self.num]
        weight=self.colors[key]
        if not weight:return
        r=np.zeros((len(terms),self.n),dtype=int)
        for (j,_),i in assign.items():
            if j:r[j:,ext[i][1]]+=1
        routes=tuple(sorted(tuple(map(int,x)) for x in r@self.mom))
        if len(set(routes))<(4 if self.boxes_only else 2):return
        assert len(set(routes))<=self.n+int(np.any(self.mom.sum(axis=0)))
        project=self.projected(terms,assign)
        ee=[("X" if f=="V" else "Xd" if f=="Vd" else f,j,c) for f,j,c in ext]
        s=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,project,legs,lines,assign,ee,s)
        x=s.get(key,{})
        if self.check<4:
            slow=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,terms,legs,lines,assign,ext,slow)
            y=slow.get(key,{})
            for k in x.keys()|y.keys():
                u=self.projected_value(x.get(k,{}).get(0,0),ext)
                v=self.projected_value(y.get(k,{}).get(0,0),ext,True)
                assert u==v,(k,u,v)
            self.check+=1
        self.sites+=1
        for (m,k),vals in x.items():
            assert m==len(routes)
            self.rows[routes][k]+=weight*self.projected_value(vals.get(0,0),ext)

def configurations(which,n):
    gg,ggg,gh,mix=M.gaugino_gluon(),C.W.g3,M.ghost_gluon(),M.mixing()
    if which=="Euler":
        # Two external gluinos force at least two gaugino-vector vertices.
        for ng in range(2,n+1):
            seq=(gg,)*ng+(ggg,)*(n-ng)
            for v in sorted(set(permutations(seq)),key=lambda vs:tuple(x.name for x in vs)):
                yield v[0],v[1:],S.Rational(1,n)
    else:
        # The exterior vector antifield fixes the cyclic start. The mix
        # carries no exterior leg and doubles one of the n inverse routes.
        vdd=L.v_dd_vertex()
        for a in range(n-1):
            for b in range(n-1-a):
                c=n-2-a-b
                seq=(mix,)+(gg,)*(1+a)+(ggg,)*b+(gh,)*c
                for v in sorted(set(permutations(seq)),key=lambda vs:tuple(x.name for x in vs)):
                    yield vdd,v,S.Integer(1)

def project(spectator,mom,pol,which):
    n=len(mom)
    slots=[spectator,0]+[j for j in range(1,n) if j!=spectator]
    r=mom.copy()
    r[spectator]=-sum(mom[j] for j in range(n) if j!=spectator)
    pp=np.array(pol,dtype=complex)
    source=M.f_part()[0].tensor
    pp[spectator]=(np.eye(4,dtype=int)[1] if which=="Euler" else source@(-r[spectator]))
    factor=2*L.num(pol[spectator]@source@mom[spectator])*(1 if which=="Euler" else -1)
    ff=("L" if which=="Euler" else "Vd","L")+("V",)*(n-2)
    ext=[(f,j,C.SYMBOLS[j]) for f,j in zip(ff,slots)]
    return r,pp,ext,factor

def exact(numerators):
    return [(rt,[(k,str(S.expand(z))) for k,z in sorted(row.items()) if z])
            for rt,row in sorted(numerators.items()) if any(row.values())]

def all_raw(spectator,mom,pol,which,probe,boxes_only=True):
    raw=defaultdict(lambda:defaultdict(lambda:S.Integer(0)))
    p,pp,ext,factor=project(spectator,mom,pol,which)
    count=checks=0
    for src,seq,w in configurations(which,len(mom)):
        rr=Bulk(p,pp,ext,probe,boxes_only)
        rr.run(T.select(src),tuple(map(T.select,seq)),ext,order=sum(q.order for q in seq))
        if not rr.sites:continue
        count+=rr.sites
        checks+=rr.check
        for r,row in rr.rows.items():
            for k,z in row.items():raw[r][k]+=factor*w*L.num(z)
        print("Wick",spectator,which,src.name,[q.name for q in seq],rr.sites,rr.check,flush=True)
    return exact(raw),{"wick_assignments":count,"full_tensor_replays":checks,"factor":str(factor)}

def calibrate():
    K=SourceFileLoader("g3_bulk",str(d/"check-bb-g3-ordinary-bulk-sewing.py")).load_module()
    mom,vec,lam=K.P0.probe(0,0)
    pol=np.array((lam,*vec))
    checks=[]
    for slot in (1,2):
        vs=tuple(j for j in (1,2) if j!=slot)
        active=np.array((-mom[0]-mom[vs[0]],mom[0],mom[vs[0]]))
        for which in ("Euler","rigid"):
            a,_=all_raw(slot,mom,pol,which,0,False)
            old=defaultdict(lambda:defaultdict(lambda:Z))
            prep=np.array((0,1,0,0)) if which=="Euler" else K.M.f_part()[0].tensor@(-active[0])
            ext=[(f,j,"CDE"[j]) for j,f in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
            factor=2*(-1 if slot==1 else 1)*(1 if which=="Euler" else -1)
            factor*=K.L.num(pol[slot]@K.M.f_part()[0].tensor@mom[slot])
            for label,vs0,w in K.D.configs(which):
                for src,seq in vs0:
                    old_ring=K.Raw(ext,active,(prep,lam,pol[vs[0]]))
                    old_ring.run(src,seq,ext,order=sum(v.order for v in seq))
                    for r,row in old_ring.data.items():
                        for k,z in row.items():old[r][k]+=factor*w*K.L.num(z)
            b=exact(old)
            assert a==b,(slot,which,len(a),len(b))
            checks.append({"spectator":slot,"channel":which,"routed_coefficients":sum(len(v) for _,v in a)})
    (d/"out/bb-g4-bulk-endpoint-g3-calibration.json").write_text(json.dumps(checks,indent=1)+"\n")
    print("Exact legacy g3 bulk normalizations and routed numerators:",checks,flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--stage",choices=("calibrate","raw","cut"),required=True)
    p.add_argument("--spectator",type=int,choices=(1,2,3),default=1)
    p.add_argument("--channel",choices=("Euler","rigid"),default="Euler")
    a=p.parse_args()
    if a.stage=="calibrate":
        calibrate()
        return
    q=d/"out"/f"bb-g4-bulk-endpoint-{a.spectator}-{a.channel}"
    rawfile=q.with_suffix(".raw.json")
    if a.stage=="raw":
        raw,stats=all_raw(a.spectator,T.MOM,T.POL,a.channel,0)
        assert raw
        rawfile.write_text(json.dumps(raw,indent=1)+"\n")
        stats.update({"routes":len(raw),"coefficients":sum(len(z) for _,z in raw),
                      "sha256":hashlib.sha256(rawfile.read_bytes()).hexdigest()})
        q.with_suffix(".wick.json").write_text(json.dumps(stats,indent=1)+"\n")
        print("Bulk raw",a.spectator,a.channel,stats,flush=True)
        return
    rec=json.loads(q.with_suffix(".wick.json").read_text())
    assert rec["sha256"]==hashlib.sha256(rawfile.read_bytes()).hexdigest()
    rr=json.loads(rawfile.read_text())
    out=defaultdict(lambda:S.Integer(0))
    for raw,poly in rr:
        r=tuple(map(tuple,raw))
        assert ZERO in r and len(set(r))==4
        r=(ZERO,)*r.count(ZERO)+tuple(x for x in r if x!=ZERO)
        key=F.scalar_symbol(tuple(dict.fromkeys(r)))
        out[str(key)]+=Q.cut(r,tuple((tuple(k),z) for k,z in poly))
    coeffs={k:str(S.expand(v)) for k,v in sorted(out.items())}
    q.with_suffix(".box.json").write_text(json.dumps(coeffs,indent=1)+"\n")
    print(a.spectator,a.channel,coeffs,flush=True)

if __name__=="__main__":main()
