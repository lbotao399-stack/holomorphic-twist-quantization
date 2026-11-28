#!/usr/bin/env python3
"""Exact original-field BMHV g^3 channel: barlambda barlambda -> Lambda V V.

Four ordered dotted-source pairs, every original external spinor/vector
index, colour tensor, and Delta0 location.  The mixed-source case is a
nonzero control only: its additional E_O insertion is not evaluated here.
"""
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import sys
import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(HERE))
import dr_g3_engine as E
import dr_g3_tensors as T


def scalar(value):
    if hasattr(value,"as_expr"):
        return str(value.as_expr())
    return str(value)


def add_result(acc,result):
    for colour,momenta in result.items():
        for external_monomial,polynomial in momenta.items():
            assert not any(external_monomial),external_monomial
            slot=acc.setdefault(colour,{})
            for degree,array in polynomial.items():
                slot[degree]=slot.get(degree,0)+array


def nonzero_entries(array):
    return [(index,scalar(array[index])) for index in np.ndindex(array.shape) if array[index]!=0]


def serialize(acc):
    return [{"colour_tensor":colour,
             "coefficient_arrays":[{"power_of_n":degree,"shape":list(array.shape),
                                    "entries":[scalar(v) for v in array.flat]}
                                   for degree,array in sorted(polynomial.items())]}
            for colour,polynomial in sorted(acc.items())]


class ColourAuditRing(E.ExactRing):
    def __init__(self,*args):
        super().__init__(*args)
        self.colour_basis=set()

    def colour(self,*args):
        result=super().colour(*args)
        if result is not None:self.colour_basis.add(result[1])
        return result


def retain_zero_tensors(acc,colours):
    for colour in colours:
        if colour not in acc:
            array=np.empty((4,4,4),dtype=object)
            array.fill(E.N_RING.zero)
            acc[colour]={0:array}


def calculate(a,b):
    gg,delta=E.exact_vertices()
    source=E.exact_operator(a,b)
    ring=ColourAuditRing(E.Model,E.ExactEngine(n_ext=3,emax=0))
    external=[("L",0,"C"),("V",1,"D"),("V",2,"E")]
    sequences=([delta,gg,gg],[gg,delta,gg],[gg,gg,delta])
    total,placements={},[]
    for position,vertices in enumerate(sequences):
        ring.colour_basis.clear()
        result=ring.run(source,vertices,external,order=3)
        local={}
        add_result(local,result)
        add_result(total,result)
        retain_zero_tensors(local,ring.colour_basis)
        retain_zero_tensors(total,ring.colour_basis)
        placements.append({"Delta0_position":position+1,"raw_numerator":serialize(local)})
    assert ring.E.uv_degrees_seen<={2},ring.E.uv_degrees_seen
    assert len(total)==6,"expected six unreduced colour tensors from full metadata enumeration"
    residues=[]
    pole_zero=True
    finite_nonzero=0
    for colour,polynomial in sorted(total.items()):
        shape=next(iter(polynomial.values())).shape
        assert shape==(4,4,4),shape
        pole=np.empty(shape,dtype=object)
        finite=np.empty(shape,dtype=object)
        # Sum the external hat power and any n-polynomial carried by the
        # exact angular numerator before extracting either coefficient.
        for index in np.ndindex(shape):
            numerator=E.N_RING.zero
            for degree,array in polynomial.items():
                coefficient=array[index]
                expression=E.polynomial_expression(coefficient)
                assert not expression.atoms(sp.Float)
                assert not expression.has(sp.Symbol("n")),"rank-four quotient must be constant"
                numerator+=coefficient*E.N**degree
            pole[index],finite[index]=E.laurent_local_parts(numerator)
            if pole[index]==0:
                exact_expression=E.polynomial_expression(numerator)
                radial_finite=-sp.diff(exact_expression,sp.Symbol("n")).subs(sp.Symbol("n"),0)/12
                assert sp.expand(finite[index]-radial_finite)==0
        nzpole=nonzero_entries(pole)
        nzfinite=nonzero_entries(finite)
        pole_zero &= not nzpole
        finite_nonzero += len(nzfinite)
        residues.append({"colour_tensor":colour,"shape":list(shape),
                         "pole":[scalar(v) for v in pole.flat],
                         "finite":[scalar(v) for v in finite.flat],
                         "nonzero_pole_entries":nzpole,"nonzero_finite_entries":nzfinite})
    return {"source_spinor_components":[a,b],"placements":placements,
            "full_raw_numerator":serialize(total),"residues":residues,
            "all_poles_zero":pole_zero,"nonzero_finite_entries":finite_nonzero,
            "colour_structures":len(total),"external_components_per_colour":64,
            "angular_half_rank_seen":sorted(ring.E.uv_degrees_seen),
            "full_dimension_radial_residue_agrees":True}


def colour_su2(colour,assignment):
    triples,deltas=colour
    names={x for t in triples for x in t}|{x for t in deltas for x in t}
    dummy=sorted(names-set(assignment))
    total=0
    def epsilon(a,b,c):
        if len({a,b,c})<3:return 0
        return (-1)**sum(u>v for i,u in enumerate((a,b,c)) for v in (a,b,c)[i+1:])
    for values in itertools.product(range(3),repeat=len(dummy)):
        cs=dict(assignment,**dict(zip(dummy,values)))
        coefficient=1
        for t in triples:coefficient*=epsilon(*(cs[x] for x in t))
        for a,b in deltas:coefficient*=int(cs[a]==cs[b])
        total+=coefficient
    return total


def nonzero_colour_witness(control):
    # A common nonzero normalization of the su(2) structure constants is
    # factored out. This checks nonzero after all Lie-tensor identities.
    arrays=[[sp.sympify(x,locals={"I":sp.I}) for x in row["finite"]]
            for row in control["residues"]]
    for values in itertools.product(range(3),repeat=5):
        assignment=dict(zip("ABCDE",values))
        factors=[colour_su2(row["colour_tensor"],assignment) for row in control["residues"]]
        if not any(factors):continue
        for component in range(64):
            total=sp.expand(sum(f*arr[component] for f,arr in zip(factors,arrays)))
            if total!=0:
                return {"structure_constants":"epsilon_abc, common normalization factored out",
                        "colour_indices":assignment,
                        "external_spinor_vector_indices":list(map(int,np.unravel_index(component,(4,4,4)))),
                        "finite_coefficient":str(total)}
    raise AssertionError("mixed control disappears in su(2); inspect its complete colour identities")


def main():
    physical={}
    for a,b in itertools.product(range(2),repeat=2):
        result=calculate(2+a,2+b)
        assert result["all_poles_zero"]
        assert result["nonzero_finite_entries"]==0
        physical[f"barlambda_{a}_barlambda_{b}"]=result
        print(f"physical {a}{b}: {result['colour_structures']} colours, pole=0, finite=0",flush=True)
    control=calculate(0,2)
    assert control["angular_half_rank_seen"]==[2]
    assert control["all_poles_zero"]
    assert control["nonzero_finite_entries"]>0
    witness=nonzero_colour_witness(control)
    output={"title":"Exact g^3 BMHV composite Ward channel on all dotted gaugino pairs",
            "action":"Stage25 pure N=1 SYM; exact original tensors reconstructed from conventions.py",
            "source":"barlambda_dot_a^A barlambda_dot_b^B",
            "output":"Lambda_i^C V_mu^D V_nu^E",
            "external_indices":{"i":list(range(4)),"mu":list(range(4)),"nu":list(range(4))},
            "coupling_order":3,"loop_order":1,"external_momentum_degree":0,
            "units":"g^3/(16*pi^2)","finite_source_prescription":"delta O_fin=delta P_fin=0",
            "topologies":"O2 + Delta0(LLL) + gg + gg; four fermion lines; every Delta0 placement",
            "angular_denominator":"(4+n)*(6+n)",
            "finite_part_formula":"-R1/12 after the verified R0=0; -2*(R1/24-5*R0/288) is the angular pole-factor intermediate only",
            "physical_pairs":physical,"nonzero_mixed_source_control":control,
            "nonzero_mixed_su2_witness":witness,"mixed_control_is_full_Ward_answer":False,
            "scope":"Complete g^3 source-insertion channel only; no antifield output, two-loop result, or matter result",
            "checks":{"all_four_dotted_pairs":True,"all_original_external_indices_retained":True,
                      "every_Delta0_placement_included":True,"all_physical_poles_zero":True,
                      "all_physical_finite_g3_coefficients_zero":True,"mixed_source_finite_control_nonzero":True,
                      "mixed_control_nonzero_after_su2_colour_contraction":True},
            "integer_arithmetic":{"checked_operations":T.CHECKED_OPERATIONS,
                                  "largest_checked_integer_bound":T.MAX_CHECKED_BOUND,
                                  "range_limit_exclusive":T.LIMIT,
                                  "all_operations_exact":True},
            "sha256_inputs":{str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (ROOT/"stage25"/"bmhv.py",ROOT/"stage25"/"conventions.py",HERE/"dr_g3_engine.py",HERE/"dr_g3_tensors.py")}}
    (HERE/"audit_dr_g3.json").write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps({"physical_pairs":4,"all_physical_poles_and_finite_coefficients_zero":True,
                      "nonzero_mixed_control_components":control["nonzero_finite_entries"],
                      "nonzero_su2_control":witness},indent=2))


if __name__=="__main__":main()
