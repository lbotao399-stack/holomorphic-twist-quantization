#!/usr/bin/env python3
"""Incoming ordinary plus-antifield and vector source, with rigid vector variation."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
V=SourceFileLoader("source_curvature_data",str(H/"check-bb-g2-ordinary-vector-antifield-curvature-sewing.py")).load_module()
E,C,L,M,F=V.E,V.C,V.L,V.M,V.F
class Lc(V.Local):
    def projected(self,terms,assign):
        # Use the ordinary full exterior vector tensor for this small local replay.
        return terms
    def projected_value(self,v,ext,slow=False):
        # The inherited local loop path leaves the physical V slot uncontracted.
        return super().projected_value(v,ext,True)

def packet(p,q,spin):
    mom=np.array((q,p))
    u=M.QV_bar_spinor()[:,spin]
    assert any(u)
    pol=np.array((np.zeros(4),u),complex)
    pp=ff=hh=S.Integer(0)
    rows=[]
    for name,src,seq,ext in C.W.census():
        if name!="bulk-plus":continue
        r=E.Bulk(mom,pol,ext,0,False)
        r.run(E.T.select(src),tuple(map(E.T.select,seq)),ext,order=2)
        h=Lc(mom,pol,ext)
        h.run(src,seq,ext,order=2)
        a=b=S.Integer(0)
        graph=[]
        for rt,num in sorted(r.rows.items()):
            n=[(k,L.num(v)) for k,v in sorted(num.items()) if v]
            if not n:continue
            i,j=F.reduce(rt,n);a+=i;b+=j
            graph.append({"route":rt,"numerator":[[k,str(z)] for k,z in n]})
        a,b=map(S.expand,(a,b))
        hx=L.num(h.hatfin)
        assert a==L.num(h.pole)==b.coeff(F.LOG)
        pp+=a;ff+=b;hh+=hx
        rows.append({"sequence":[v.name for v in seq],"ordinary_attachments":r.sites,
                     "local_attachments":h.sites,"pole":str(a),"barred_finite":str(b),"hat":str(hx),"routes":graph})
    p1,f1,h1=map(S.expand,(pp,ff,hh))
    return {"gluino_momentum":p,"plus_antifield_momentum":q,"spin":spin,"pole":str(p1),
            "barred_finite":str(f1),"hat":str(h1),"cycles":rows}

if __name__=="__main__":
    out=[packet(p,q,s) for p,q in V.P0 for s in (2,3)]
    for r in out:print(r["gluino_momentum"],r["spin"],r["pole"],r["hat"],r["barred_finite"],flush=True)
    (H/"out/bb-g2-ordinary-plus-antifield-vector-variation.json").write_text(json.dumps(out,indent=1)+"\n")
