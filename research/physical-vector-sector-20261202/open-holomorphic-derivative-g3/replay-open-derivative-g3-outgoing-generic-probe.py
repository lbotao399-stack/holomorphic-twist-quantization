#!/usr/bin/env python3
"""Ordinary barred outgoing g^3 form factors at a noncommuting SU(2) probe."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
from collections import defaultdict
import argparse
import json
import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(HERE/f"{name}.py")).load_module()

P=load("replay-open-derivative-barred-partners")
G=P.G
M=load("bmhv-routed-finite-masters")
O=load("check-open-derivative-outgoing-pole")
A=G.SU.A
COLOR=(1,2,1,1,3)
MOM=((1,2,0,1),(-1,1,2,0),(0,1,-1,2))
POL=((0,0,1,0),(1,0,1,0),(0,1,0,1))

class Ring(G.Ring):
    def __init__(self,ext,mom,pol,colors,mode):
        super().__init__(ext,np.array(mom),mode)
        self.polar=tuple(np.asarray(p,complex) for p in pol)
        self.colors=dict(zip("ABCDE",colors))

    def evaluate(self,terms,legs,lines,assign,externals,results):
        ck=self.colour(terms,lines,assign,externals)
        if ck is None:
            return
        wt=O.contract(ck[1],self.colors)
        if not wt:
            return
        routes=np.zeros((len(terms),3),dtype=int)
        for (vertex,_),leg in assign.items():
            if vertex:
                routes[vertex:,leg]+=1
        layout=tuple(tuple(map(int,row)) for row in routes)
        label=(tuple(t.name for t in terms),tuple(sorted((leg,vertex) for (vertex,_),leg in assign.items())))
        temp=defaultdict(lambda:defaultdict(dict))
        G.B.Ring.evaluate(self,terms,legs,lines,assign,externals,temp)
        poly=self.data.setdefault(layout,{}).setdefault(label,defaultdict(complex))
        for color,values in temp.items():
            assert color==ck[1]
            for (m,k),val in values.items():
                assert m==len(routes)
                if 0 not in val:
                    continue
                a=val[0]
                for v in self.polar:
                    a=np.tensordot(a,v,axes=(0,0))
                poly[k]+=a*complex(wt)

def expr(q):
    return S.expand(q)

def reference(part,colors,mom,pol,hat=False):
    path=(f"out/open-relative-outgoing-hat/simplex-{part}.json" if hat else
          f"out/open-relative-outgoing-{part}-simplex.json")
    raw=json.loads((HERE/path).read_text())
    tab=O.unpack_table(raw)
    l,v1,v2=[A.LEGS[j][k] for j,k in enumerate(("L","V","V"))]
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    a4=S.Matrix(G.L.A4).applyfunc(S.nsimplify)
    subs=dict(zip(l,pol[0]))
    for vars, vec in zip((v1,v2,q,p1,p2),(*pol[1:],*mom)):
        subs.update(zip(vars,a4*S.Matrix(vec)))
    return expr(O.su2(tab,colors).subs(subs,simultaneous=True))

def run(part,flip=False):
    colors=COLOR if not flip else (*COLOR[:3],COLOR[4],COLOR[3])
    mom=MOM if not flip else (MOM[0],MOM[2],MOM[1])
    pol=POL if not flip else (POL[0],POL[2],POL[1])
    assert np.linalg.matrix_rank(mom)==3
    assert all(np.any(np.array(mom)[[i for i in range(3) if bits>>i&1]].sum(axis=0)) for bits in range(1,8))
    assert all(np.linalg.matrix_rank((m,v))==2 for m,v in zip(mom[1:],pol[1:]))
    rows={}
    out=S.Integer(0)
    finite=S.Integer(0)
    for name,ext,src,seq,mode in P.work():
        if name!=part or sum(t.order for t in seq)>2:
            continue
        ring=Ring(ext,mom,pol,colors,mode)
        ring.run(src,seq,ext,order=3)
        key="|".join(t.name for t in seq)
        group=[]
        for route,gs in sorted(ring.data.items()):
            for (names,legs),tensor in sorted(gs.items()):
                coeff=[(k,G.L.num(v)) for k,v in sorted(tensor.items()) if abs(v)>1e-12]
                if not coeff:
                    continue
                routed=tuple(tuple(map(int,v)) for v in np.asarray(route)@mom)
                a,b=M.reduce(routed,coeff)
                out+=a
                finite+=b
                group.append({"routes":routed,"vertices":names,"attachments":legs,
                              "numerator":[[k,str(v)] for k,v in coeff],
                              "pole":str(a),"barred_finite":str(b)})
        if group:
            rows[key]=group
    out,finite=expr(out),expr(finite)
    assert out==reference(part,colors,mom,pol),(part,out,reference(part,colors,mom,pol))
    assert finite.coeff(M.LOG)==out
    print(part,"swapped",flip,"records",sum(map(len,rows.values())),"pole",out,flush=True)
    print("barred finite",finite,flush=True)
    return {"records":rows,"pole":str(out),"barred_finite":str(finite)}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    p.add_argument("--amplitudes",type=Path,help="Write the exact compact table without numerators")
    p.add_argument("--part",choices=("rigid","gauge","both"),default="both")
    a=p.parse_args()
    result={}
    for part in ("rigid","gauge") if a.part=="both" else (a.part,):
        rows=run(part)
        other=run(part,True)
        assert rows["pole"]==other["pole"]
        assert expr(S.sympify(rows["barred_finite"])-S.sympify(other["barred_finite"]))==0
        result[part]=rows
    payload={"colors":COLOR,"momenta":MOM,"polarizations":POL,
             "scalar_master_routes":{str(k):r for k,r in sorted(M.MASTER.items(),key=lambda z:str(z[0]))},
             "bose_and_analytic_poles":True,"family":result}
    a.output.write_text(json.dumps(payload,indent=2)+"\n")
    if a.amplitudes:
        for family in result.values():
            for group in family["records"].values():
                for row in group:
                    del row["numerator"]
        a.amplitudes.write_text(json.dumps(payload,separators=(",",":"))+"\n")
if __name__=="__main__":
    main()
