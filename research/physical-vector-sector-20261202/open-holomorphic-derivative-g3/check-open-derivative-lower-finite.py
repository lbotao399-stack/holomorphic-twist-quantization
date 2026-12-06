#!/usr/bin/env python3
"""Check the complete lower primitive finite term on the SU(3) Cartan probe."""
import argparse
import importlib.util
import json
from pathlib import Path

directory=Path(__file__).resolve().parent

def load(name,file):
    s=importlib.util.spec_from_file_location(name,directory/file)
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m

S3=load("su3_witness","check-open-derivative-su3-single-longitudinal.py")
B=load("bubble","replay-open-derivative-lower-bubble-finite.py")
S,A=S3.S,B.A
colors={"A":3,"B":8,"C":3,"D":8}
cs={(a,b):S3.casimir_tensor(a,b) for a in range(1,9) for b in range(1,9)}

def contract(color):
    return S.Rational(S3.color_four(color,colors,cs))/3

class TriangleCensus(A.B.Ring):
    def __init__(self):
        super().__init__(A.MD.Model,A.B.Engine(2,2))
        self.checked=0

    def evaluate(self,terms,legs,lines,assign,externals,results):
        color=self.colour(terms,lines,assign,externals)
        if color:
            self.checked+=1
            assert contract(color[1])==0, color

def main():
    p=argparse.ArgumentParser()
    p.add_argument("edge",type=Path)
    p.add_argument("interior",type=Path)
    p.add_argument("ordinary_pole",type=Path)
    a=p.parse_args()
    edge,interior,pole=(json.loads(n.read_text()) for n in (a.edge,a.interior,a.ordinary_pole))
    assert edge==interior and len(edge)==7 and sum(map(len,edge.values()))==20
    q,pv=[A.L.LEGS[i]["p"] for i in range(2)]
    d,v=A.L.LEGS[0]["D"],A.L.LEGS[1]["V"]
    pa,pb=q[0],pv[0]
    F=pv[1]*v[0]-pv[0]*v[1]
    def strip_v(key,table):
        return S.cancel(sum(contract(k)*x for k,x in S3.lower_table({key:table.get(key,{})}).items())/(S.I*d*F))
    source = bulk = const = S.S.Zero
    found={}
    for key in sorted(set(edge)|set(pole)):
        value,finite=strip_v(key,pole),strip_v(key,edge)
        if value or finite:
            found[key.split(" :: ")[1].split(",")[0]]=(value,finite)
        if key.startswith("source"):
            source+=value
        else:
            bulk+=value
        const+=finite
    assert found=={
        "minus_gaugino_antifield*f_nl":(-9*pa/4,-9*pa/2),
        "f_nl*minus_gaugino_antifield":(9*pb/4,9*pb/2),
        "connection*f_lin*minus_gaugino_antifield":(5*pb/4,31*pb/12),
        "f_lin*f_nl":(3*pb,6*pb),
        "f_nl*f_lin":(-3*pa,-6*pa),
        "connection*f_lin*f_lin":(-3*pa/2,-3*pa),
    }
    assert S.expand(source-(-9*pa+14*pb)/4)==0
    assert S.expand(bulk-(-18*pa+12*pb)/4)==0
    assert S.expand(const-(-162*pa+157*pb)/12)==0
    rigid=A.rigid_vertex()
    g3=A.barred(A.R.R.g3)
    for part,src in A.relative_sources(False).items():
        for seq in ((rigid,g3),(g3,rigid)):
            tri=TriangleCensus()
            tri.run(src,seq,B.ext,order=2)
            print("Triangle Wick color layouts:",part,[x.name for x in seq],tri.checked)
            if part=="partial":
                assert tri.checked>0
    print("Independent bubble quadratures, both routed log weights, and rational constants verified.")

if __name__=="__main__":
    main()
