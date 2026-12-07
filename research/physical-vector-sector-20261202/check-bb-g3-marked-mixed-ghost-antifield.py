#!/usr/bin/env python3
"""Direct marked Majorana BMHV g^3 packet: gauge ghost, gluino antifield, vector."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import permutations
import json
import sympy as S

H = Path(__file__).resolve().parent
T = SourceFileLoader("marked_two_rigid", str(H/"check-bb-g3-marked-minus-antifield-tensor.py")).load_module()
G = SourceFileLoader("marked_general_color", str(H/"check-bb-g3-marked-minus-antifield-general-color.py")).load_module()
B,C,M,U,R,E = T.B,T.C,T.M,T.U,T.R,T.E
colors = {}


def color(key):
    if key not in colors:
        topology, weight = G.reduce_color(key)
        assert 2*weight == C.weights(key,3)[0]
        direct, f = G.direct_gl3(key)
        assert (direct == int(-6*weight)*f).all()
        colors[key] = topology, S.Rational(weight)
    return colors[key][1]
p,q,r = [S.symbols(f"{v}0:4") for v in ("p","q","r")]
ext = [("c",0,"C"),("D",1,"D"),("V",2,"E")]


def packet(j,mark):
    groups=defaultdict(lambda:{"n":0,"nonzero":0,"value":[S.Integer(0)]*4})
    import run_ff as V
    src=C.A.contract_source(V.RS.operators()["ff"]["E" if mark=="operator" else "O"])
    mandatory=(C.A.U.jgauge(j),)+( (M.delta0(),) if mark=="bulk" else () )
    room=3-sum(v.order for v in mandatory)
    sequences=set()
    for vertices in U.L.sequences(V.ORD,room):
        if sum(v.order for v in vertices)<=room:
            sequences.update(permutations((*mandatory,*vertices)))
    for seq in sorted(sequences,key=lambda ss:tuple(v.name for v in ss)):
        req=3-sum(v.order for v in seq)
        selected=[t for t in src.terms if t.order==req]
        if not selected:continue
        g=groups[(tuple(t.name for t in selected),tuple(t.name for t in seq))]
        prm=R(M.Model,E["Parameters"](3,1))
        uv=R(M.Model,B.Engine(3,1))
        def attach(*args):
            prm.store={};uv.store={}
            R.evaluate(prm,*args)
            E["attach"](uv,*args)
            data=T.entries(prm)
            assert data==T.entries(uv), (j,mark,seq,args[0])
            g["n"]+=1
            if data:g["nonzero"]+=1
            for (_,key,exp,n,i),z in data.items():
                assert sum(exp)==1 and n>=1,(key,exp,n,z)
                if n==1:g["value"][i[0]]+=-2*color(key)*z*S.prod(v**e for v,e in zip(p+q+r,exp))
        prm.evaluate=attach
        prm.run(B.Vertex(src.name,selected,0),seq,ext,order=3)
    return [{"source_terms":k[0],"vertices":k[1],"attachments":v["n"],
             "nonzero_before_SU2_color":v["nonzero"],"signed_engine_finite_per_Cadj_f":[str(S.expand(x)) for x in v["value"]]}
            for k,v in groups.items() if v["n"]]


def main():
    rows=[]
    for j in range(4):
        groups={mark:packet(j,mark) for mark in ("operator","bulk")}
        # For this row, the physical minus coordinate is the negative of
        # the engine coordinate. The other components are left in engine units.
        vals=[S.expand(sum(S.sympify(g["signed_engine_finite_per_Cadj_f"][i])
                           for gs in groups.values() for g in gs)) for i in range(4)]
        print(j,vals,{k:sum(g["attachments"] for g in gs) for k,gs in groups.items()},flush=True)
        rows.append({"engine_antifield_component":j,"groups":groups,"signed_engine_finite_per_Cadj_f":list(map(str,vals))})
    expected = [S.I*p[1]+p[2], -S.I*p[0]+p[3], -p[0]-S.I*p[3], -p[1]+S.I*p[2]]
    assert rows[1]["signed_engine_finite_per_Cadj_f"] == list(map(str,[z/12 for z in expected]))
    assert all(z=="0" for j in (0,2,3) for z in rows[j]["signed_engine_finite_per_Cadj_f"])
    assert all(len(row["groups"]["bulk"])==0 for row in rows)
    assert all(sum(v["attachments"] for v in row["groups"]["operator"])==56 for row in rows)
    assert rows[1]["groups"]["operator"]
    (H/"out/bb-g3-marked-mixed-ghost-antifield.json").write_text(json.dumps({
        "angular_and_shifted_parameter_equal_per_attachment":True,
        "gl3_full_dual_basis_check":True,
        "color_keys":[{"key":k,"topology":v[0],"weight_per_Cadj_f":str(v[1])}
                      for k,v in sorted(colors.items())], "results":rows},indent=2)+"\n")

if __name__=="__main__":main()
