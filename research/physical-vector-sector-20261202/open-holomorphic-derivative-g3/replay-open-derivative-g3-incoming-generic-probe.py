#!/usr/bin/env python3
"""Independent incoming three-exterior contributions at the outgoing probe."""
import argparse
import json
from pathlib import Path
import numpy as np
import sympy as S
from importlib.machinery import SourceFileLoader

H=Path(__file__).resolve().parent
R=SourceFileLoader("outgoing_generic",str(H/"replay-open-derivative-g3-outgoing-generic-probe.py")).load_module()
P,G,O,M,A=R.P,R.G,R.O,R.M,R.A
COLOR,MOM,POL=R.COLOR,R.MOM,R.POL
RIGID_CARTESIAN=-2*(G.L.MINV@np.array((POL[0][2],POL[0][3],0,0)))
a4=S.Matrix(G.L.A4).applyfunc(S.nsimplify)
q=a4*S.Matrix(MOM[0])
EULER=q[1]*POL[0][2]-q[0]*POL[0][3]

class Ring(R.Ring):
    def evaluate(self,terms,legs,lines,assign,externals,results):
        # Incoming antifield is an inert external singleton, never a loop edge.
        for (node,slot), index in assign.items():
            if externals[index][0]=="D":
                assert terms[node].slots[slot].f=="D"
        return super().evaluate(terms,legs,lines,assign,externals,results)

def reference(part,hat=False):
    if part in ("plain","connection"):
        filepart={"plain":"partial","connection":"connection"}[part]
        reference=H/f"out/open-relative-vvv/{'hat-' if hat else ''}simplex-{filepart}.json"
        ant=False
    else:
        reference=H/("out/open-relative-incoming-antifield-hat/simplex.json" if hat else
                     "out/open-relative-incoming-antifield-simplex.json")
        ant=True
    if part=="plain" and not hat:
        raw={}
        for shard in sorted((H/"out/open-relative-vvv/plain-poles").glob("*.json")):
            data=json.loads(shard.read_text())
            assert not (raw.keys() & data.keys())
            raw.update(data)
        assert raw
    else:
        raw=json.loads(reference.read_text())
    tab=O.unpack_table(raw)
    subs={}
    for j,m in enumerate(MOM):
        subs.update(zip(A.LEGS[j]["p"],a4*S.Matrix(m)))
    for j,p in enumerate((RIGID_CARTESIAN,*POL[1:])):
        if j==0 and ant:
            subs[A.LEGS[0]["D"]]=EULER
        else:
            subs.update(zip(A.LEGS[j]["V"],a4*S.Matrix(p).applyfunc(S.nsimplify)))
    return S.expand(sum(O.contract(k,dict(zip("ABCDE",COLOR)))*v.xreplace(subs)
                        for k,v in tab.items()))

def run(part):
    rows={}
    pole=S.S.Zero
    finite=S.S.Zero
    for name,ext,src,seq,mode in P.work():
        if not (name==part or part=="antifield" and name.startswith("anti-")) or sum(v.order for v in seq)>3:
            continue
        # Passing exactly the vector slots ensures the inert λ-antifield is not polarized a second time.
        pol=(RIGID_CARTESIAN,*POL[1:]) if part!="antifield" else POL[1:]
        phase=S.S.One if part!="antifield" else EULER
        ring=Ring(ext,MOM,pol,COLOR,mode)
        ring.run(src,seq,ext,order=3)
        data=[]
        for rt,gs in sorted(ring.data.items()):
            routed=tuple(tuple(map(int,v)) for v in np.asarray(rt)@MOM)
            for (names,legs),tensor in sorted(gs.items()):
                grouped=[(k,S.expand(phase*G.L.num(v))) for k,v in sorted(tensor.items()) if abs(v)>1e-12]
                if not grouped:
                    continue
                pp,ff=M.reduce(routed,grouped)
                pole+=pp
                finite+=ff
                data.append(dict(routes=routed,vertices=names,attachments=legs,
                                 numerator=[[k,str(v)] for k,v in grouped],pole=str(pp),barred_finite=str(ff)))
        if data:
            rows[name+"|"+"|".join(v.name for v in seq)]=data
    pole,finite=S.expand(pole),S.expand(finite)
    pref=reference(part)
    assert pole==pref,(part,pole,pref)
    assert finite.coeff(M.LOG)==pole
    return {"records":rows,"pole":str(pole),"barred_finite":str(finite),"explicit_hat_finite":str(reference(part,True))}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("results",type=Path)
    p.add_argument("--part",choices=("plain","connection","antifield","all"),default="all")
    p.add_argument("--amplitudes",type=Path)
    a=p.parse_args()
    families={}
    for part in ("plain","connection","antifield") if a.part=="all" else (a.part,):
        r=run(part)
        families[part]=r
        print(part,sum(map(len,r["records"].values())),r["pole"],r["explicit_hat_finite"],flush=True)
        print("barred finite",r["barred_finite"],flush=True)
    payload={"colors":COLOR,"momenta":MOM,"polarizations":POL,
             "scalar_master_routes":{str(k):r for k,r in sorted(M.MASTER.items(),key=lambda z:str(z[0]))},
             "family":families}
    a.results.write_text(json.dumps(payload,indent=2)+"\n")
    if a.amplitudes:
        for family in families.values():
            for group in family["records"].values():
                for row in group:
                    del row["numerator"]
        a.amplitudes.write_text(json.dumps(payload,separators=(",",":"))+"\n")
if __name__=="__main__":main()
