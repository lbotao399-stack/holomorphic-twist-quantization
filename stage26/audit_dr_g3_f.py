#!/usr/bin/env python3
"""Exact order-g^3 original-source BMHV Ward coefficient f*barlambda -> LLV.

The complete original external tensors and unreduced colour tensors are
retained. E_O and the odd-source (-Delta0,O) insertion are evaluated
separately. Linear and nonlinear sources are kept separate through the
pole test, so no cancellation between unequal radial tensor ranks is used.
"""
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
import dr_g3_f_vertices as F
import dr_g3_tensors as T
from audit_dr_g3 import (ColourAuditRing,add_result,retain_zero_tensors,
                         serialize,scalar,nonzero_entries,colour_su2,
                         nonzero_colour_witness)


def add_accumulator(total,source,sign=1):
    for colour,polynomial in source.items():
        destination=total.setdefault(colour,{})
        for power,array in polynomial.items():
            destination[power]=destination.get(power,0)+array*sign


def residues(accumulator):
    output=[]
    all_poles_zero=True
    finite_nonzero=0
    for colour,polynomial in sorted(accumulator.items()):
        shape=next(iter(polynomial.values())).shape
        assert shape==(4,4,4),shape
        pole=np.empty(shape,dtype=object)
        finite=np.empty(shape,dtype=object)
        for index in np.ndindex(shape):
            numerator=E.N_RING.zero
            for power,array in polynomial.items():
                expression=E.polynomial_expression(array[index])
                assert not expression.atoms(sp.Float)
                numerator+=array[index]*E.N**power
            pole[index],finite[index]=E.laurent_local_parts(numerator)
        nonzero_poles=nonzero_entries(pole)
        nonzero_finite=nonzero_entries(finite)
        all_poles_zero &= not nonzero_poles
        finite_nonzero += len(nonzero_finite)
        output.append({"colour_tensor":colour,"shape":list(shape),
                       "pole":[scalar(value) for value in pole.flat],
                       "finite":[scalar(value) for value in finite.flat],
                       "nonzero_pole_entries":nonzero_poles,
                       "nonzero_finite_entries":nonzero_finite})
    return {"residues":output,"all_poles_zero":all_poles_zero,
            "nonzero_finite_entries":finite_nonzero,"colour_structures":len(output)}


def calculate(dot):
    sources=F.sources(dot)
    external=[("L",0,"C"),("L",1,"D"),("V",2,"E")]
    source_pieces={}
    parts={}
    total={}
    for part in ("E","Delta0"):
        vertex=sources["E" if part=="E" else "O"]
        assert len(vertex.terms)==2
        accumulated_part={}
        for source_term in vertex.terms:
            source_order=vertex.order+source_term.order
            assert source_order in (0,1)
            source_kind="linear" if source_order==0 else "nonlinear"
            expected_half_rank=2-source_order
            piece_name=part+"_"+source_kind
            single=E.B.Vertex(vertex.name+"_"+source_kind,[source_term],vertex.order)
            ring=ColourAuditRing(E.Model,E.ExactEngine(n_ext=3,emax=0))
            accumulated_piece={}
            sequences=[]
            for sequence in F.sequences(part):
                if source_order+sum(v.order for v in sequence)!=3:
                    continue
                ring.colour_basis.clear()
                evaluated=ring.run(single,sequence,external,order=3)
                local={}
                add_result(local,evaluated)
                retain_zero_tensors(local,ring.colour_basis)
                add_accumulator(accumulated_piece,local)
                local_residues=residues(local)
                assert local_residues["all_poles_zero"],(dot,piece_name,[v.name for v in sequence],"uncancelled sequence pole")
                sequences.append({"vertices":[v.name for v in sequence],
                                  "raw_numerator":serialize(local),
                                  "all_poles_zero":local_residues["all_poles_zero"],
                                  "nonzero_finite_entries":local_residues["nonzero_finite_entries"]})
                print(f"dot={dot} {piece_name}: {' '.join(v.name for v in sequence)}, "
                      f"colours={len(local)}, poles_zero={local_residues['all_poles_zero']}, "
                      f"finite_nonzero={local_residues['nonzero_finite_entries']}",flush=True)
            assert ring.E.uv_degrees_seen<={expected_half_rank},(piece_name,ring.E.uv_degrees_seen)
            piece_residues=residues(accumulated_piece)
            assert piece_residues["all_poles_zero"],(dot,piece_name,"uncancelled rank-specific pole")
            source_pieces[piece_name]={"source_term":source_term.name,"source_coupling_order":source_order,
                                       "angular_half_rank":expected_half_rank,
                                       "angular_half_rank_seen":sorted(ring.E.uv_degrees_seen),
                                       "sequence_count":len(sequences),"sequences":sequences,
                                       "raw_numerator":serialize(accumulated_piece),**piece_residues}
            add_accumulator(accumulated_part,accumulated_piece)
        parts[part]={"raw_numerator":serialize(accumulated_part),**residues(accumulated_part)}
        sign=1 if part=="E" else sources["Delta0_insertion_order_sign"]
        assert sign==(1 if part=="E" else -1)
        add_accumulator(total,accumulated_part,sign)
    answer={"source_dotted_index":dot,"source_pieces":source_pieces,"parts":parts,
            "full_raw_numerator":serialize(total),"Delta0_insertion_order_sign":-1,
            "all_rank_specific_poles_zero":all(p["all_poles_zero"] for p in source_pieces.values()),
            **residues(total)}
    assert answer["all_poles_zero"]
    if answer["nonzero_finite_entries"]:
        try:
            witness=nonzero_colour_witness(answer)
        except AssertionError:
            witness=None
        if witness is not None:
            witness["external_spinor_spinor_vector_indices"]=witness.pop("external_spinor_vector_indices")
            a,b,mu=witness["external_spinor_spinor_vector_indices"]
            exchanged_assignment=dict(witness["colour_indices"])
            exchanged_assignment["C"],exchanged_assignment["D"]=exchanged_assignment["D"],exchanged_assignment["C"]
            exchanged_index=int(np.ravel_multi_index((b,a,mu),(4,4,4)))
            exchanged=sp.expand(sum(colour_su2(row["colour_tensor"],exchanged_assignment)*
                                      sp.sympify(row["finite"][exchanged_index],locals={"I":sp.I})
                                      for row in answer["residues"]))
            witness["exchanged_external_fermions_finite_coefficient"]=str(exchanged)
            witness["fermion_exchange_antisymmetry"]=exchanged==-sp.sympify(witness["finite_coefficient"],locals={"I":sp.I})
            assert witness["fermion_exchange_antisymmetry"],witness
        answer["su2_nonzero_witness"]=witness
    else:
        answer["su2_nonzero_witness"]=None
    return answer


def spinor_tensor_identity(results):
    """Verify a lossless two-component rewriting of every computed tensor.

    The table is checked against all original 4x4x4 external entries for
    both source components, including the vanishing undotted outputs.
    It is a presentation of the already computed result, not amplitude
    input, a restriction of external fields, or a coefficient fit.
    """
    table=[
        ((('A','C','x0'),('B','D','x1'),('E','x0','x1')),(),sp.Rational(-1,3),sp.Rational(-1,6)),
        ((('A','C','x0'),('B','E','x1'),('D','x0','x1')),(),sp.Rational(2,3),sp.Rational(-2,3)),
        ((('A','D','x0'),('B','C','x1'),('E','x0','x1')),(),sp.Rational(1,6),sp.Rational(1,3)),
        ((('A','D','x0'),('B','E','x1'),('C','x0','x1')),(),sp.Rational(2,3),sp.Rational(-2,3)),
        ((('A','E','x0'),('B','C','x1'),('D','x0','x1')),(),sp.Rational(-1,3),sp.Rational(1,3)),
        ((('A','E','x0'),('B','D','x1'),('C','x0','x1')),(),sp.Rational(-1,3),sp.Rational(1,3)),
        ((('A','x0','x1'),('C','x0','x2'),('E','x1','x2')),(('B','D'),),sp.Integer(0),sp.Rational(-5,2)),
        ((('A','x0','x1'),('D','x0','x2'),('E','x1','x2')),(('B','C'),),sp.Rational(5,2),sp.Integer(0)),
    ]
    checked=0
    for dot in (0,1):
        rows=results[str(dot)]["residues"]
        assert len(rows)==len(table)
        for row,(triples,deltas,first,second) in zip(rows,table):
            assert tuple(tuple(x) for x in row["colour_tensor"][0])==triples
            assert tuple(tuple(x) for x in row["colour_tensor"][1])==deltas
            for i,j,mu in itertools.product(range(4),repeat=3):
                expected=sp.I*sum((first*int(i==2+dot)*int(j==2+b)
                                  +second*int(i==2+b)*int(j==2+dot))
                                  *E.CV.EPS_UP[b,c]*E.CV.SIG[mu][0,c]
                                  for b,c in itertools.product(range(2),repeat=2))
                index=int(np.ravel_multi_index((i,j,mu),(4,4,4)))
                actual=sp.sympify(row["finite"][index],locals={"I":sp.I})
                assert sp.expand(actual-expected)==0,(dot,row["colour_tensor"],i,j,mu)
                checked+=1
    return {"prefactor":"i*g^3/(16*pi^2)",
            "first_spinor_tensor":"delta_(dot_a)^(dot_b)*epsilon^(dot_c dot_d)*sigma^mu_(+ dot_d)",
            "second_spinor_tensor":"epsilon^(dot_b dot_d)*delta_(dot_a)^(dot_c)*sigma^mu_(+ dot_d)",
            "external_dotted_spinor_indices":["dot_b","dot_c"],
            "original_undotted_external_spinor_entries":"all zero, included in the verification",
            "coefficient_table":[{"colour_tensor":[triples,deltas],"first":str(first),"second":str(second)}
                                 for triples,deltas,first,second in table],
            "exact_original_tensor_entries_checked":checked,"all_pass":True}


def main():
    results={}
    for dot in (0,1):
        results[str(dot)]=calculate(dot)
    assert any(result["su2_nonzero_witness"] is not None for result in results.values()),"no physical nonzero colour witness"
    report={"title":"Exact original-source BMHV f barlambda to Lambda Lambda V coefficient at order g^3",
            "source":"f^A barlambda_dot_a^B, completed by its original BV antifield term",
            "output":"Lambda_i^C Lambda_j^D V_mu^E",
            "external_indices":{"i":list(range(4)),"j":list(range(4)),"mu":list(range(4))},
            "units":"g^3/(16*pi^2)","coupling_order":3,"loop_order":1,"external_momentum_degree":0,
            "formula":"finite(E_O) - finite(Delta0,O) + (delta S_fin,O) + s4 delta O_fin - delta P_fin",
            "finite_bulk_prescription":"b=0; a=-(b-a)_required; (delta S_fin,O) has no LLV contribution",
            "finite_source_prescription":"delta O_fin=delta P_fin=0",
            "angular_denominator":"(4+n)*(6+n)",
            "finite_part_formula":"-R1/12 after R0=0 at each source piece and rank; 5*R0/144-R1/12 is only the angular pole-factor intermediate, not the full massive finite term when R0 is nonzero",
            "full_dotted_results":results,
            "verified_spinor_tensor_identity":spinor_tensor_identity(results),
            "all_rank_specific_poles_zero":all(v["all_rank_specific_poles_zero"] for v in results.values()),
            "integer_arithmetic":{"checked_operations":T.CHECKED_OPERATIONS,
                                  "largest_checked_integer_bound":T.MAX_CHECKED_BOUND,
                                  "range_limit_exclusive":T.LIMIT,"all_operations_exact":True},
            "sha256_inputs":{str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (ROOT/"stage25"/"bmhv.py",ROOT/"stage25"/"conventions.py",ROOT/"stage25"/"model.py",
                                          HERE/"dr_g3_engine.py",HERE/"dr_g3_tensors.py",HERE/"dr_g3_f_vertices.py")},
            "scope":"Complete 1PI one-loop g^3 LLV field output in the stated finite bulk/source prescription; no other external field or antifield output is claimed"}
    (HERE/"audit_dr_g3_f.json").write_text(json.dumps(report,indent=2)+"\n")
    summary={dot:{"all_rank_specific_poles_zero":result["all_rank_specific_poles_zero"],
                  "colour_structures":result["colour_structures"],"nonzero_finite_entries":result["nonzero_finite_entries"],
                  "su2_nonzero_witness":result["su2_nonzero_witness"]}
             for dot,result in results.items()}
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
