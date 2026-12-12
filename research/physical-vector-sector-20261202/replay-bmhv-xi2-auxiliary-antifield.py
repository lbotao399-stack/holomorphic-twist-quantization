"""Replay the one-loop BMHV rigid-degree-two auxiliary-antifield sector.

Run: python replay-bmhv-xi2-auxiliary-antifield.py /path/to/pinned-stage25
"""
import collections
import itertools
import json
import runpy
from pathlib import Path

import numpy as np

R = runpy.run_path(str(Path(__file__).with_name("replay-bmhv-xi2-minus-antifield.py")))
B, M = R["B"], R["MD"]
# The engine's D slot is an unpropagated, scalar exterior slot here.
B.PARITY["D"] = 1  # The actual field in the slot is the odd auxiliary antifield.
x = M.XI @ M.C4
gg = M.gaugino_gluon()


def direct_vertex(first, second, name):
    return B.Vertex(name, [
        B.Term([B.Slot("L","y"),B.Slot("L","z"),B.Slot("D","a")],
               -1j*M.g*np.outer(first,second),
               bilinears=[("c",0,["m"]),("c",1,["m"])],
               colour=[("a","y","z")],name=name,order=1)],0)


def rigid_vertex():
    return B.Vertex("auxiliary_rigid_interaction",[
        B.Term([B.Slot("V","y"),B.Slot("L","z"),B.Slot("D","a")],
               -M.g*np.array([x@M.G5@g for g in M.GAM]),
               bilinears=[("c",1,[])],colour=[("a","y","z")],
               name="auxiliary_bar_V_lambda"),
        B.Term([B.Slot("V","y",hat=True,label="m"),B.Slot("L","z"),B.Slot("D","a")],
               -M.g*x,bilinears=[("c",1,["m"])],colour=[("a","y","z")],
               name="auxiliary_hat_V_lambda")],1)


def read_attachment(store):
    result = {}
    for label, by_color in store.items():
        for color, by_mom in by_color.items():
            for mom, by_hat in by_mom.items():
                for n, tensor in by_hat.items():
                    for index, z in np.ndenumerate(tensor):
                        if abs(z)>1e-12:
                            result[label,color,mom,n,index]=R["rational"](z)
    return result


def evaluate(source, seq, ext, order, max_degree):
    pair = [R["ParamRing"](M.Model,R["Parameters"](len(ext),max_degree)),
            R["ParamRing"](M.Model,B.Engine(len(ext),max_degree))]
    stats = collections.Counter()
    nonzero = []
    sums = collections.defaultdict(int)

    def evaluate_both(*args):
        stats["candidate_attachments"] += 1
        for ring in pair:
            ring.store = {}
        R["ParamRing"].evaluate(pair[0],*args)
        R["attach"](pair[1],*args)
        p,t = [read_attachment(r.store) for r in pair]
        assert p == t, (p,t)
        if p:
            names = ";".join(term.name for term in args[0])
            stats["nonzero_attachments"] += 1
            stats[names] += 1
            nonzero.append((names,len(p)))
        for key,val in p.items():
            sums[key] += val

    pair[0].evaluate = evaluate_both
    pair[0].run(source,seq,ext,order=order)
    residue = {k:v for k,v in sums.items() if v!=0}
    assert all(k[3] > 0 for k in residue)
    return {"counts":dict(stats),
            "nonzero_tensor_residue_components":len(residue),
            "negative_control_finite_components":[
                {"tensor":str(k),"finite":str(-2*v)}
                for k,v in sorted(residue.items()) if k[3]==1]}


def main():
    # Strictly barred direct defect is identically zero before any integration.
    C = M.CV
    rows = [C.XI4.T*C.C4*g for g in C.GAMMA]
    assert all(sum(row[0,i]*row[0,j] for row in rows)==0
               for i,j in itertools.product(range(4),repeat=2))
    direct = direct_vertex(x@M.G5,x,"auxiliary_master_defect_hat")
    mixed = rigid_vertex()
    out = {}
    for n in (1,2,3):
        ext = [("D",0,"A")]+[("V",j,"BCD"[j-1]) for j in range(1,n+1)]
        out[f"g{n+1}_direct_{n}_vectors"] = evaluate(direct,(gg,)*n,ext,n+1,3-n)
    ext = [("D",0,"A"),("L",1,"B"),("L",2,"C")]
    for src,seq,order,label in [(direct,(gg,gg),3,"direct"),
                               (M.delta0(),(mixed,gg),2,"mixed_forward"),
                               (M.delta0(),(gg,mixed),2,"mixed_reverse")]:
        out["g3_two_gauginos_"+label] = evaluate(src,seq,ext,order,0)
    assert [row["counts"]["candidate_attachments"] for row in out.values()]==[4,16,96,32,96,96]
    assert all(row["counts"].get("nonzero_attachments",0)==0 for row in out.values())
    opposite = np.array([0,0,1,0])@M.C4
    altered = direct_vertex(opposite,x,"nonphysical_opposite_chirality")
    control = evaluate(altered,(gg,gg),ext,3,0)
    assert control["counts"]["nonzero_attachments"]==32
    assert control["negative_control_finite_components"]
    print(json.dumps({"taylor_and_shifted_simplex_agree_per_attachment":True,
                      "physical_amplitudes":out,"opposite_chirality_control":control},indent=2))


if __name__ == "__main__":
    main()
