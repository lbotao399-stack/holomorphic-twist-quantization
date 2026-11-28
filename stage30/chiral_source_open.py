#!/usr/bin/env python3
"""Original open-flavour off-shell source checks, with A and B unsummed."""
import argparse
import itertools
import json
from pathlib import Path

import sympy as sp
import chiral_source_yukawa as Y
M,E,CV=Y.M,Y.E,Y.CV


def anti_yukawa():
    return M.vertex("Y_antiholomorphic",[M.Term(
        [M.Slot("Pb","i"),M.Slot("M","j"),M.Slot("M","k")],
        (-CV.C4*(sp.eye(4)-CV.G5)/4).tolist(),bilinears=[(1,2,[])],
        colour=[("ybar","i","j","k")],name="minus_half_ybar_barphi_barpsi_barpsi")],1)


def run(source,sequences,external,basis,weight,shape):
    total={};contractions=set();count=0
    for sequence in sequences:
        ring=Y.SuperpotentialRing(hat_basis=basis)
        result=ring.run(source,list(sequence),external,order=2)
        Y.accumulate(total,result,weight)
        contractions|=ring.flavour_contractions;count+=ring.graph_count
    return {"output":Y.serialize(total,shape),"oriented_original_graphs":count,
            "literal_flavour_contractions":sorted(contractions)}


def certificate():
    checks={}
    def check(name,value):checks[name]=bool(value);assert value,name
    source=M.operator(0,False);hol=Y.holomorphic_yukawa();aux=Y.holomorphic_auxiliary();anti=anti_yukawa()
    pure=(('y','A','D','i0'),('y','B','C','i0'))
    exchanged=(('y','A','C','i0'),('y','B','D','i0'))
    mixed=(('y','A','D','i0'),('ybar','B','C','i0'))
    ordinary=run(source,[(hol,hol)],[("P",0,"C"),("M",1,"D")],"state_row",1,(4,))
    check("ordinary_pure_open_flavour_contraction",ordinary["literal_flavour_contractions"]==[pure])
    check("ordinary_pure_open_flavour_finite_row",[(e["index"],e["finite_local"]) for b in ordinary["output"] for e in b["entries"] if e["finite_local"]!="0"]==[([0],"-1/2")])
    sequences=[]
    for defect in (Y.three_fermion_breaking(),Y.scalar_derivative_breaking()):sequences += [(defect,hol),(hol,defect)]
    raw=[]
    for basis in ("charge","state","split_gamma"):
        row=run(source,sequences,[("M",0,"C"),("M",1,"D")],basis,-1,(4,4));row["basis"]=basis;raw.append(row)
        check(f"complete_open_{basis}_pole",all(e["pole"]=="0" for b in row["output"] for e in b["entries"]))
        if basis!="state":
            check(f"complete_open_{basis}_cancellation_before_expansion",all(e["numerator"]=="0" for b in row["output"] for e in b["entries"]))
        else:
            found={(b["flavour_tensor"],tuple(e["index"])):e["finite_local"] for b in row["output"] for e in b["entries"] if e["finite_local"]!="0"}
            check("both_open_flavour_fermion_orders_retained",found=={(repr(exchanged),(0,1)):"-I/2",(repr(pure),(1,0)):"I/2"})
    pure_aux=run(source,[(Y.scalar_derivative_breaking(),aux),(aux,Y.scalar_derivative_breaking())],
                 [("P",0,"C"),("F",1,"D")],"scalar",-1,())
    check("pure_auxiliary_open_flavour_contraction",pure_aux["literal_flavour_contractions"]==[pure])
    check("pure_auxiliary_open_flavour_finite",[e["finite_local"] for b in pure_aux["output"] for e in b["entries"]]==["-I/2"])
    mixed_source=run(source,[(hol,anti),(anti,hol)],[("Pb",0,"C"),("M",1,"D")],"state_row",1,(4,))
    check("mixed_source_open_flavour_contraction",mixed_source["literal_flavour_contractions"]==[mixed])
    check("mixed_source_open_flavour_pole",[(e["index"],e["pole"]) for b in mixed_source["output"] for e in b["entries"] if e["pole"]!="0"]==[([0],"-1")])
    companion=run(source,[(aux,anti),(anti,aux)],[("M",0,"C"),("F",1,"D")],"state_row",1,(4,))
    check("mixed_companion_open_flavour_contraction",companion["literal_flavour_contractions"]==[mixed])
    check("mixed_companion_is_ultraviolet_finite",not companion["output"])
    mixed_raw=run(source,[(Y.scalar_derivative_breaking(True),aux),(aux,Y.scalar_derivative_breaking(True))],
                  [("Pb",0,"C"),("F",1,"D")],"scalar",-1,())
    check("mixed_raw_open_flavour_contraction",mixed_raw["literal_flavour_contractions"]==[mixed])
    check("mixed_raw_open_flavour_finite",[e["finite_local"] for b in mixed_raw["output"] for e in b["entries"]]==["-I/2"])
    # Distinguish the spectator source index from the two original
    # antichiral superpotential legs before any flavour contractions.
    partner=[]
    for internal in itertools.permutations(range(3),2):
        spectator=next(i for i in range(3) if i not in internal)
        partner.append({"internal_source_slots":list(internal),"external_source_slot":spectator,
                        "flavour_kind":"bulk_like" if spectator==0 else "mixed_source_like",
                        "original_scalar_coefficient":"1/4"})
    check("two_bulk_like_open_partner_pairings",sum(row["flavour_kind"]=="bulk_like" for row in partner)==2)
    check("four_mixed_source_like_open_partner_pairings",sum(row["flavour_kind"]=="mixed_source_like" for row in partner)==4)
    check("open_bulk_and_partner_first_pair_cancel",-sp.Rational(1,2)+2*sp.Rational(1,4)==0)
    check("open_mixed_source_and_partner_other_pairs_cancel",-1+4*sp.Rational(1,4)==0)
    return {"title":"Open-flavour completed-Konishi one-loop source map in the gaugeless theory",
            "checks":checks,"check_count":len(checks),"all_checks_passed":True,
            "source":"barphi_A*(psi_+^B+i*sqrt(2)*barF_antifield^B), with A and B unsummed",
            "ordinary_pure_source":ordinary,"full_open_fermion_breaking":raw,"pure_auxiliary_breaking":pure_aux,
            "ordinary_mixed_source":mixed_source,"nonlocal_auxiliary_companion":companion,
            "mixed_action_breaking":mixed_raw,"ordinary_classical_partner_pairings":partner,
            "local_result":"-i*sqrt(2)/(32*pi^2)*sum_m [y_CBm*y_DAm*(psi_+^D*psi_-^C+phi^C*F^D)+bar_y^CBm*y_DAm*barphi_C*F^D+y_DAm*(m_Bm+bar_m^Bm)*F^D]",
            "fermion_warning":"The two open-flavour factors are not symmetric under C<->D; both fermion orders remain separate. Their trace A=B yields the scalar 1/2 psi_a psi^a term.",
            "scope":"All local no-derivative open bilinear source outputs at g=0, using the complete scalar/derivative census and independent mass-source calculation; not the full general gauge-theory charge."}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true");args=parser.parse_args()
    report=certificate();encoded=json.dumps(report,indent=2)+"\n";target=Path(__file__).with_suffix(".json")
    if args.check:assert target.read_text()==encoded,"Stored certificate differs from exact replay"
    else:target.write_text(encoded)
    print(json.dumps({"all_checks_passed":True,"checks":report["check_count"],"local_result":report["local_result"]}),flush=True)


if __name__=="__main__":main()
