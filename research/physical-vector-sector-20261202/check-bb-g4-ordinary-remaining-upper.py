#!/usr/bin/env python3
"""Direct ordinary pure-vector and gluino-antifield upper source graphs."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,hashlib,json
from itertools import permutations
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
G=SourceFileLoader("gluino_pair",str(d/"check-bb-g4-ordinary-gluino-pair.py")).load_module()
O=SourceFileLoader("pure_vector_chain",str(d/"ordered-bb-vector-cycle.py")).load_module()
T,C,B,L,M,F=G.T,G.C,G.B,G.L,G.M,G.F
NAMES=("vector","source-minus","bulk-plus","bulk-minus")

def sewn(name,mom,pol):
    result=np.array(pol,dtype=complex)
    if name=="vector":
        result[0]=M.QV_bar_spinor()@pol[0]
        return result,1
    ey=np.einsum("m,mab->ab",mom[0],np.array([M.C4@t for t in M.GAM]))@(1j*pol[0])
    return result,ey[0 if name=="bulk-plus" else 1]

def raw_for(name,mom,pol,probe,hat=False,shortcut=True,only_linear=False,interior=False):
    n=len(mom)
    pol,sgn=sewn(name,mom,pol)
    raw=T.empty()
    if not sgn and not only_linear:
        result={"wick_assignments":0,"full_tensor_replays":0,"ordered_vector_chains":0,
                "zero_from_exterior_euler_projection":True}
        if hat:result.update({"pole":"0","explicit_hat_finite":"0"})
        return raw,result
    sites,checks=0,0
    pole,hatfin=0,0
    chain_pole=chain_hat=S.Integer(0)
    chains=0
    for fam,src,seq,ext in C.census(n):
        if fam!=name:continue
        if interior:
            # No exterior spectator lives at the source for a full-transfer box.
            terms=[t for t in src.terms if len(t.slots)==2]
            if not terms:continue
            src=B.Vertex(src.name,terms,src.order)
        bare=fam=="vector" and len(seq)==n and all(q.name=="3g" for q in seq)
        if only_linear and not bare:continue
        if bare and shortcut and hat and n==4:
            H=SourceFileLoader("primitive_hat",str(d/"check-bb-g4-vector-pentagon-hats.py")).load_module()
            colors=C.PROBES[n][probe]
            for perm in permutations(range(n)):
                w=O.color(tuple(colors[j] for j in perm))
                if not w:continue
                p0,h0=H.averages(H.numerator(pol,perm))
                chain_pole+=w*p0
                chain_hat+=w*h0
                chains+=1
            print("Leading primitive-vector chain",chains,chain_pole,chain_hat,flush=True)
            continue
        if bare and shortcut and not hat:
            for _,r,row in O.internal(mom,pol,C.PROBES[n][probe]):
                chains+=1
                rt=tuple(sorted(r))
                for k,v in row:raw[rt][k]+=complex(S.sympify(v))
            continue
        r=G.Two(mom,pol,ext,probe,hat)
        r.run(src if hat else T.select(src),seq if hat else tuple(map(T.select,seq)),ext,order=n)
        T.add(raw,r.rows)
        sites+=r.sites
        checks+=r.check
        pole+=r.pole
        hatfin+=r.hatfin
        if r.sites:print("Wick",name,hat,[v.name for v in seq],r.sites,r.check,flush=True)
    summ={"wick_assignments":sites,"full_tensor_replays":checks,"ordered_vector_chains":chains}
    if hat:summ.update({"pole":str(S.expand(L.num(sgn*pole)+chain_pole)),
                         "explicit_hat_finite":str(S.expand(L.num(sgn*hatfin)+chain_hat))})
    elif sgn!=1:
        for row in raw.values():
            for k in row:row[k]*=sgn
    return raw,summ

def calibrate():
    Q=SourceFileLoader("g3",str(d/"check-bb-g3-ordinary-upper-finite.py")).load_module()
    mom=np.array(((1,0,2,0),(0,1,0,1),(1,-1,1,0)))
    pol=np.array(((0,0,1,0),(1,0,0,1),(0,1,1,-1)))
    out={}
    for name in NAMES:
        new,_=raw_for(name,mom,pol,0)
        old=T.empty()
        for fam,src,seq,ext in Q.C.C.census(3):
            if fam!=name:continue
            mm,pp,sgn=list(Q.C.partners(name,mom,tuple(pol[1:]),pol[0]))[0]
            ring=Q.All(ext,mm,pp,sgn)
            ring.run(src,seq,ext,order=3)
            for r,row in ring.rows.items():
                key=tuple(sorted(tuple(map(int,x)) for x in np.array(r)@mm))
                for k,z in row.items():old[key][k]+=z
        a,b=G.exact_raw(new),G.exact_raw(old)
        assert a==b,(name,len(a),len(b))
        out[name]=sum(len(p) for r,p in a)
        assert out[name]>0
    (d/"out/bb-g4-remaining-upper-g3-calibration.json").write_text(json.dumps(out,indent=1)+"\n")
    print(out,flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--family",choices=NAMES,default="vector")
    p.add_argument("--stage",choices=("raw","hat","reduce","calibrate"),required=True)
    p.add_argument("--probe",type=int,choices=(0,1,2),default=0)
    p.add_argument("--interior",action="store_true")
    a=p.parse_args()
    if a.stage=="calibrate":
        calibrate()
        return
    path=d/"out"/f"bb-g4-upper-{a.family}-{a.probe}{'-interior' if a.interior else ''}"
    rawfile=path.with_suffix(".raw.json")
    if a.stage!="reduce":
        raw,rec=raw_for(a.family,T.MOM,T.POL,a.probe,a.stage=="hat",interior=a.interior)
        if a.stage=="raw":
            order=G.exact_raw(raw)
            assert order or rec.get("zero_from_exterior_euler_projection")
            assert all(len(set(r))==len(r) for r,_ in order)
            rawfile.write_text(json.dumps(order,indent=1)+"\n")
            rec.update({"routes":len(order),"monomials":sum(len(x) for _,x in order),
                        "sha256":hashlib.sha256(rawfile.read_bytes()).hexdigest()})
        path.with_suffix(".hat.json" if a.stage=="hat" else ".wick.json").write_text(json.dumps(rec,indent=1)+"\n")
        print("Result",a.family,a.probe,a.stage,rec,flush=True)
        return
    data=json.loads(rawfile.read_text())
    receipt=json.loads(path.with_suffix(".wick.json").read_text())
    assert receipt["sha256"]==hashlib.sha256(rawfile.read_bytes()).hexdigest()
    stage=path.with_suffix(".routes.jsonl")
    if not stage.exists():stage.write_text(json.dumps(receipt)+"\n")
    rows=[json.loads(x) for x in stage.read_text().splitlines()]
    assert rows[0]==receipt and len(rows)-1<=len(data)
    total=[0,0]
    with stage.open("a",buffering=1) as f:
        for i,(rt,poly) in enumerate(data):
            if i+1<len(rows):
                r,x=rows[i+1]
                assert r==rt
                v=list(map(S.sympify,x))
            else:
                v=F.reduce(tuple(map(tuple,rt)),[(tuple(k),x) for k,x in poly])
                f.write(json.dumps([rt,list(map(str,v))])+"\n")
                print("Integrated route",i+1,"of",len(data),"pole",v[0],flush=True)
            for j in range(2):total[j]+=v[j]
    pole,fin=map(S.expand,total)
    assert pole==fin.coeff(F.LOG)
    final={"family":a.family,"probe":a.probe,"pole":str(pole),"finite":str(fin)}
    path.with_suffix(".json").write_text(json.dumps(final,indent=1)+"\n")
    print("Finished",a.family,"pole",pole,"boxes",sum(z.name.startswith("box_") for z in fin.free_symbols),
          "triangles",sum(z.name.startswith("triangle_") for z in fin.free_symbols),flush=True)
if __name__=="__main__":main()
