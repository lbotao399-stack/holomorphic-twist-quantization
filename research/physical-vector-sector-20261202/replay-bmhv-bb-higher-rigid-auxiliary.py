"""Check all rigid degree three and four local bb packets with an auxiliary antifield.

Run: python replay-bmhv-bb-higher-rigid-auxiliary.py /path/to/pinned-stage25
"""
import itertools
import json
import runpy
from pathlib import Path

import numpy as np

A = runpy.run_path(str(Path(__file__).with_name("replay-bmhv-xi2-auxiliary-antifield.py")))
B, M = A["B"], A["M"]
B.PARITY["J"], B.HAS_AXIS["J"] = 0, False  # unpropagated ghost or gaugino antifield
gg, gh, mix = A["gg"], M.ghost_gluon(), M.mixing()
vaux = A["rigid_vertex"]()
x = A["x"]
aux = A["direct_vertex"](x@M.G5,x,"auxiliary_master_defect_hat")
aux.terms[0].order, aux.order = 0, 1
delta = M.delta0()
ordinary = M.product(M.f_part("A"),M.f_part("B"),"bb")
marked = B.Vertex("marked_bb",[
    term for source in [M.product(M.E_f("A"),M.f_part("B"),"left"),
                        M.product(M.f_part("A"),M.E_f("B"),"right")]
    for term in source.terms],0)
cstar = B.Vertex("ghost_antifield_cc",[
    B.Term([B.Slot("c","y"),B.Slot("c","z"),B.Slot("J","a")],
           np.array(M.g/2),colour=[("a","y","z")],name="ghost_antifield_cc")],1)


def dotted(j):
    return B.Vertex(f"dotted_antifield_{j}",[
        B.Term([B.Slot("J","a"),B.Slot("c","b"),B.Slot("L","c")],-M.g*np.eye(4)[j],
               bilinears=[("c",2,[])],colour=[("a","b","c")],
               name=f"gauge_dotted_antifield_{j}")],1)


def evaluate(res, name, external, src, sequences, order, degree, expect):
    ext = [(f,i,"CDE"[i]) for i,f in enumerate(external)]
    sequences = {s for q in sequences for s in itertools.permutations(q)}
    rows = []
    for seq in sorted(sequences,key=lambda p:tuple(v.name for v in p)):
        r = A["evaluate"](src,seq,ext,order,degree)
        assert not r["nonzero_tensor_residue_components"]
        assert not r["counts"].get("nonzero_attachments",0)
        rows.append({"vertex_order":[v.name for v in seq],
                     "attachments":r["counts"].get("candidate_attachments",0)})
    assert sum(r["attachments"] for r in rows)==expect,(name,rows)
    res[name] = {"g_order":order,"attachments":expect,"orders_checked":len(rows),
                 "orders_with_candidate_attachments":[r for r in rows if r["attachments"]]}


def main():
    results = {}
    rows = [
        ("t3_two_aux_lambda_bulk2",("D","D","L"),ordinary,[(aux,vaux,gg),(aux,vaux)],3,0,32),
        ("t3_two_aux_lambda_bulk1",("D","D","L"),ordinary,[(delta,vaux,vaux)],3,0,48),
        ("t3_two_aux_lambda_cut",("D","D","L"),marked,[(vaux,vaux),(vaux,vaux,gg)],3,0,112),
        ("t3_aux_antighost_lambda_bulk2",("D","cb","L"),ordinary,[(aux,mix,gh,gg)],3,0,32),
        ("t3_aux_antighost_lambda_bulk1",("D","cb","L"),ordinary,[(delta,vaux,mix,gh)],3,0,96),
        ("t3_aux_antighost_lambda_cut",("D","cb","L"),marked,[(vaux,mix,gh),(vaux,mix,gh,gg)],3,0,224),
        ("t4_three_aux_bulk2",("D","D","D"),ordinary,[(aux,vaux,vaux)],3,0,24),
        ("t4_three_aux_cut",("D","D","D"),marked,[(vaux,vaux,vaux)],3,0,48),
        ("t4_two_aux_antighost_bulk2",("D","D","cb"),ordinary,[(aux,vaux,mix,gh)],3,0,32),
        ("t4_two_aux_antighost_cut",("D","D","cb"),marked,[(vaux,vaux,mix,gh)],3,0,96),
        ("t4_aux_two_antighosts_bulk2",("D","cb","cb"),ordinary,[(aux,mix,mix,gh,gh)],3,0,32),
        ("t4_aux_two_antighosts_cut",("D","cb","cb"),marked,[(vaux,mix,mix,gh,gh)],3,0,192),
        ("t4_aux_ghost_antifield_bulk2",("D","J"),ordinary,[(aux,mix,mix,cstar)],2,0,0),
        ("t4_aux_ghost_antifield_cut",("D","J"),marked,[(vaux,mix,mix,cstar)],2,0,32),
    ]
    for j in (2,3):
        da=dotted(j)
        for n in (0,1):
            for family,src,seq in [("bulk2",ordinary,(aux,mix,da)),
                                   ("bulk1",ordinary,(delta,vaux,mix,da)),
                                   ("cut",marked,(vaux,mix,da))]:
                seqs = [seq]+([seq+(gg,),seq+(gh,),seq+(M.three_gluon(),)] if n else [])
                expect = (16 if n==0 else 256) if family=="cut" else 0
                rows.append((f"t3_aux_dotted_{j}_{n}_vectors_{family}",
                             ("D","J","V") if n else ("D","J"),src,seqs,2+n,1-n,expect))
    for row in rows:
        evaluate(results,*row)
    assert sum(v["attachments"] for v in results.values()) == 1544
    print(json.dumps({"taylor_and_parameter_equal_per_attachment":True,
                      "all_physical_residues_zero":True,"ordered_attachments":1544,
                      "packets":results},indent=2))


if __name__=="__main__":
    main()
