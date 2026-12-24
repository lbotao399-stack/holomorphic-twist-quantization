"""Replay remaining physical primitive packets of contracted BMHV bb.

Run: python replay-bmhv-bb-residual-local-packets.py /path/to/pinned-stage25
"""
import itertools
import json
import runpy
from pathlib import Path
import numpy as np

A=runpy.run_path(str(Path(__file__).with_name("replay-bmhv-xi2-auxiliary-antifield.py")))
B,M=A["B"],A["M"]
B.PARITY["J"],B.HAS_AXIS["J"]=0,False  # nonpropagating even antifields
gg,gh,v3,mix,delta=A["gg"],M.ghost_gluon(),M.three_gluon(),M.mixing(),M.delta0()
ordinary=M.product(M.f_part("A"),M.f_part("B"),"bb")
marked=B.Vertex("marked_bb",[t for v in [
    M.product(M.E_f("A"),M.f_part("B"),"left"),
    M.product(M.f_part("A"),M.E_f("B"),"right")] for t in v.terms],0)


def dotted(j):
    return B.Vertex(f"dotted_antifield_{j}",[
        B.Term([B.Slot("J","a"),B.Slot("c","b"),B.Slot("L","c")],
               -M.g*np.eye(4)[j],bilinears=[("c",2,[])],
               colour=[("a","b","c")],name=f"gauge_dotted_antifield_{j}")],1)


cstar=B.Vertex("ghost_antifield",[
    B.Term([B.Slot("c","y"),B.Slot("c","z"),B.Slot("J","a")],
           np.array(M.g/2),colour=[("a","y","z")],name="ghost_antifield_cc")],1)


def permutations(seqs):
    return sorted({s for q in seqs for s in itertools.permutations(q)},
                  key=lambda s:tuple(v.name for v in s))


def dressed(items,order):
    return [items+extra for a in range(order-sum(v.order for v in items)+1)
            for extra in itertools.combinations_with_replacement((gg,gh,v3),a)]


def evaluate(src,fields,order,depth,seqs,expected):
    ext=[(f,i,"CDE"[i]) for i,f in enumerate(fields)]
    total=0
    records=[]
    for seq in permutations(seqs):
        row=A["evaluate"](src,seq,ext,order,depth)
        count=row["counts"].get("candidate_attachments",0)
        assert not row["counts"].get("nonzero_attachments",0)
        assert not row["nonzero_tensor_residue_components"]
        if count:
            records.append({"sequence":[v.name for v in seq],"attachments":count})
        total+=count
    assert total==expected
    return {"g_order":order,"attachments":total,"cyclic_sequences":records}


def main():
    res={
        "t1_three_gauginos_operator_cut":evaluate(marked,("L","L","L"),3,0,
                                                     [(gg,)*n for n in (1,2,3)],576),
        "t1_three_gauginos_bulk_mark":evaluate(ordinary,("L","L","L"),3,0,
                                                  [(delta,gg,gg)],576),
        "t3_ghost_antifield_gaugino_operator_cut":evaluate(marked,("J","L"),2,0,
                                                             dressed((cstar,mix,mix),2),64),
        "t3_ghost_antifield_gaugino_bulk_mark":evaluate(ordinary,("J","L"),2,0,
                                                          dressed((cstar,mix,mix,delta),2),0),
    }
    for j in (2,3):
        for n in (2,3):
            fields=("J","L") if n==2 else ("J","L","V")
            ph=dotted(j)
            res[f"t2_dotted_{j}_g{n}_operator_cut"]=evaluate(
                marked,fields,n,3-n,dressed((ph,mix),n),32 if n==2 else 512)
            res[f"t2_dotted_{j}_g{n}_bulk_mark"]=evaluate(
                ordinary,fields,n,3-n,dressed((ph,mix,delta),n),0)
    count=sum(v["attachments"] for v in res.values())
    assert count==2304
    print(json.dumps({"physical_attachments":count,"all_residues_zero":True,
                      "taylor_and_parameter_agree_before_summing":True,"packets":res},indent=2))


if __name__=="__main__":
    main()
