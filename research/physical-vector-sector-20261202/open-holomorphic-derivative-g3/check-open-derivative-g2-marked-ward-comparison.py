#!/usr/bin/env python3
"""Independent marked traces and comparison with the already assembled ordinary diagrams."""
import argparse
import json
from pathlib import Path
import sympy as S
import run_ff_derivative as R

Q = __import__("check-open-derivative-g2-two-point-bulk-sewing")
L,B,M = R.L,R.B,R.MD
G = Q.G
HERE = Path(__file__).resolve().parent
EXT=[("L",0,"C"),("V",1,"D")]


def difference(vertices):
    ts=[]
    for v, pref in zip(vertices,(1,-1)):
        for t in v.terms:
            ts.append(B.Term(t.slots,pref*t.tensor,t.mom_slots,t.hat_mom,t.bilinears,t.colour,t.name,t.order))
    return B.Vertex("marked_relative",ts,0)


def call():
    directives={}
    bulk=G.W.coupled_source(0)
    dirs=[]
    for kind in ("partial","connection"):
        E = difference([R.sources(s,kind,0)[0] for s in ("A","B")])
        directives["source "+kind]=[E,L.sequences(R.R.ORD,2)]
    directives["bulk evanescent defect"]=[bulk,[(R.R.D0,R.R.gg),(R.R.gg,R.R.D0)]]
    R.enable_scaled_angular()
    for name,(v,seq) in directives.items():
        ans=L.run_family(v,seq,EXT,2,3)
        assert all(row["pole"]=="0" for a in ans.values() for row in a.values()),name
        dirs.append((name,ans))
    return dict(dirs)


def eval_mark(table,row):
    p,q=row["momenta_gluino_then_vector"]
    v=row["vector_polarization"]
    spin=row["dotted_component"]+1
    c=dict(zip("ABCD",row["colors_inputs_gluino_vector"]))
    sub={}
    for j,k in enumerate((p,q)):
        sub.update(zip(L.LEGS[j]["p"],Q.A@S.Matrix(k)))
    sub.update(zip(L.LEGS[1]["V"],Q.A@S.Matrix(v)))
    sub.update(zip(L.LEGS[0]["L"],S.eye(4)[:,spin]))
    parts={}
    for name,graphs in table.items():
        parts[name]=S.expand(sum(G.P.color(L.ck_load(k),c)*S.sympify(t["fin"]).xreplace(sub)
                                for rs in graphs.values() for k,t in rs.items()))
    return parts


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--check-saved",action="store_true",help="Replay projections from stored marked traces")
    args=ap.parse_args()
    path=HERE/"out/open-relative-g2-direct-marked-ward.json"
    saved=json.loads(path.read_text()) if args.check_saved else None
    table=saved["graph_table"] if saved else call()
    assert len(table["source partial"])==14
    assert not table["source connection"] and not table["bulk evanescent defect"]
    base=json.loads((HERE/"out/open-relative-g2-bare-ward-assembly.json").read_text())
    out=[]
    for r in base:
        marked=eval_mark(table,r["projection"])
        ordinary=S.sympify(r["bare_ward_finite_signed_source"])
        assert S.expand(ordinary-sum(marked.values()))==0,(marked,ordinary)
        print(marked,"ordinary",ordinary,flush=True)
        out.append({"projection":r["projection"],"independently_marked":{a:str(b) for a,b in marked.items()},
                    "ordinary":str(ordinary),"difference":str(S.expand(ordinary-sum(marked.values())))})
    result={"graph_table":table,"probes":out}
    if saved:
        assert result==saved
    else:
        path.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
