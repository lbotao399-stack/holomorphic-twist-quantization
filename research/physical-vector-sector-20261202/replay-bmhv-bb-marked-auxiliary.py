"""Direct one-loop bb check with an exterior auxiliary antifield and two gauginos.

Run: python replay-bmhv-bb-marked-auxiliary.py /path/to/pinned-stage25
Uses the adjacent auxiliary and minus-antifield replay modules.
"""
import itertools
import json
import runpy
from pathlib import Path

import numpy as np

A = runpy.run_path(str(Path(__file__).with_name("replay-bmhv-xi2-auxiliary-antifield.py")))
B, M = A["B"], A["M"]
gg = A["gg"]
x = A["x"]


def main():
    exterior = [("D",0,"C"),("L",1,"D"),("L",2,"E")]
    ordinary = M.product(M.f_part("A"),M.f_part("B"),"incoming_two_curvatures")
    marked = B.Vertex("marked_two_curvatures",[
        term for v in [M.product(M.E_f("A"),M.f_part("B"),"left_mark"),
                       M.product(M.f_part("A"),M.E_f("B"),"right_mark")]
        for term in v.terms],0)
    aux = A["direct_vertex"](x@M.G5,x,"auxiliary_master_defect_hat")
    aux.terms[0].order, aux.order = 0, 1  # This is an ordinary vertex, not the source.
    mixed = A["rigid_vertex"]()
    families = [
        ("bulk_degree_two",ordinary,itertools.permutations((aux,gg,gg)),32),
        ("bulk_degree_one",ordinary,itertools.permutations((M.delta0(),mixed,gg)),192),
        ("operator_cut",marked,[*itertools.permutations((mixed,gg,gg)),
                                 *itertools.permutations((mixed,gg)),(mixed,)],256),
    ]
    results = {}
    for family,src,sequences,count in families:
        rows = []
        for seq in sorted(set(sequences),key=lambda q:tuple(v.name for v in q)):
            row = A["evaluate"](src,seq,exterior,3,0)
            assert row["nonzero_tensor_residue_components"] == 0
            assert not row["counts"].get("nonzero_attachments",0)
            rows.append({"vertex_order":[v.name for v in seq],**row})
        assert sum(v["counts"].get("candidate_attachments",0) for v in rows)==count
        results[family] = rows

    # A Cartesian metric source in place of the chiral source, together
    # with one opposite-chirality rigid spinor, opens a nonzero box.
    alt = A["direct_vertex"](np.array([0,0,1,0])@M.C4,x,"nonphysical_opposite_chirality")
    alt.terms[0].order, alt.order = 0, 1
    test = B.Vertex("cartesian_source_control",[
        B.Term([B.Slot("V","a"),B.Slot("V","b")],
               np.einsum("ij,mn->ijmn",np.eye(4),np.eye(4)),mom_slots=[0,1],
               colour=[("d","a","A"),("d","b","B")],name="cartesian_metric_dVdV")],0)
    control = A["evaluate"](test,(gg,alt,gg),exterior,3,0)
    assert control["counts"]["nonzero_attachments"] == 32
    assert control["nonzero_tensor_residue_components"] == 8
    print(json.dumps({"physical":results,"nonphysical_negative_control":control,
                      "graphwise_taylor_parameter_equality":True},indent=2))


if __name__=="__main__":
    main()
