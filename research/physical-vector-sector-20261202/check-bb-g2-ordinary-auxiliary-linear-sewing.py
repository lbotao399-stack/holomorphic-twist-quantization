#!/usr/bin/env python3
"""Compare the oriented linear auxiliary connector and direct source triangle."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
R=SourceFileLoader("aux_source",str(H/"replay-bb-g2-ordinary-auxiliary-antifield-source.py")).load_module()
C=R.M.CV
q=S.symbols("q:4")
slash=sum((x*g for x,g in zip(q,C.GAMMA)),S.zeros(4))
q2=sum(x*x for x in q)
num=S.I*slash*C.C4.inv()
row=S.I*C.XI4.T*C.C4*C.G5*slash
assert (num*row.T-q2*C.XI4).applyfunc(S.expand)==S.zeros(4,1)
assert (row*num-q2*C.XI4.T).applyfunc(S.expand)==S.zeros(1,4)
assert C.XI4.T*C.C4*C.G5==C.XI4.T*C.C4
assert all((C.C4*g).T==C.C4*g for g in C.GAMMA)
ext=[("L",0,"C"),("L",1,"D")]
out=[]
for item in json.loads((H/"out/bb-g2-ordinary-auxiliary-antifield-source.json").read_text()):
    mom=np.array(item["momenta"])
    spin=item["spin_component"]
    pol=np.array((np.eye(4,dtype=int)[spin],R.M.XI),complex)
    bs=R.G.Two(mom,pol,ext,0,False)
    hs=R.G.Two(mom,pol,ext,0,True)
    seq=(R.gg,R.gg)
    bs.run(R.T.select(R.source),tuple(map(R.T.select,seq)),ext,order=2)
    hs.run(R.source,seq,ext,order=2)
    actual={rt:{k:S.sympify(v) for k,v in n} for rt,n in R.G.exact_raw(bs.rows)}
    direct={}
    for packet in item["packets"]:
        for rt0,mon in packet["routes"]:
            d=direct.setdefault(tuple(map(tuple,rt0)),{})
            for k,v in mon:
                d[tuple(k)]=S.expand(d.get(tuple(k),0)+S.sympify(v))
    direct={rt:{k:v for k,v in n.items() if v} for rt,n in direct.items() if any(n.values())}
    assert actual==direct,(item["momenta"],spin,actual,direct)
    pole,hat=map(R.L.num,(hs.pole,hs.hatfin))
    assert pole==hat==0
    out.append({"momenta":item["momenta"],"spin_component":spin,
                "matched_routes":len(actual),"matched_monomials":sum(map(len,actual.values())),
                "local_wick_attachments":hs.sites,"pole":str(pole),"explicit_hat_finite":str(hat)})
assert sum(r["matched_routes"] for r in out)>0
(H/"out/bb-g2-ordinary-auxiliary-linear-sewing.json").write_text(json.dumps({
    "two_sided_connector_identity":"spinor xi0 for barred, nonzero connector momentum",
    "not_the_complete_ward_combination":True,"checks":out},indent=1)+"\n")
