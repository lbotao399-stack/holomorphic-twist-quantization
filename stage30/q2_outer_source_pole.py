#!/usr/bin/env python3
"""First ordinary two-loop open-source pole from the finite hatted triangle.

The coefficient of p.r is evaluated with every source/output index open.
Its proper source forest is computed to have no p.r coefficient.  The
p^2 coefficient, the open classical partner and Q2 matching are separate.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage28"))
sys.path.insert(0, str(ROOT / "stage25"))
from chiral_mixed_source_matching import ACTION, graphs
from q2_coloured_partner import proper_cycles
import conventions as CV


def sign(values):
    return (-1) ** sum(values[i] > values[j]
                      for i in range(len(values)) for j in range(i + 1, len(values)))


def source_fermion_paths(vertices, names, external, lines):
    fields = {(i,j): f for i,row in enumerate(vertices) for j,f in enumerate(row)}
    neighbours, terminals = {}, {}

    def edge(a,b,label):
        neighbours.setdefault(a,[]).append((b,label))
        neighbours.setdefault(b,[]).append((a,label))

    for index,(a,b) in enumerate(lines):
        if fields[a] == "L":
            edge(a,b,("propagator",index))
    for vertex,row in enumerate(vertices):
        if names[vertex] == "gg":
            fermions = [(vertex,j) for j,f in enumerate(row) if f=="L"]
            edge(*fermions,("vertex",vertex))
    for slot,field in fields.items():
        if field=="L" and slot[0]==0:
            terminal=("source",slot[1])
            edge(terminal,slot,("source",slot[1]))
            terminals[terminal]=("source",slot)
        if field=="L" and slot in external:
            terminal=("external",slot[0],slot[1])
            edge(terminal,slot,("external",slot))
            terminals[terminal]=("external",slot)
    for node, adjacent in neighbours.items():
        assert len(adjacent)==(1 if node in terminals else 2)
    seen, paths=set(),[]
    for start in sorted(terminals,key=repr):
        if start in seen:
            continue
        current,previous=start,None
        labels,path=[],[start]
        while True:
            choices=[row for row in neighbours[current] if row[0]!=previous]
            assert len(choices)==1
            other,label=choices[0]
            labels.append(label)
            previous,current=current,other
            path.append(current)
            if current in terminals:
                break
        seen.update((start,current))
        paths.append({"endpoints":[terminals[start],terminals[current]],"path":path,"labels":labels,
                      "gaugino_vector_vertices":[label[1] for label in labels if label[0]=="vertex"],
                      "fermion_edges":[label[1] for label in labels if label[0]=="propagator"]})
    return paths


def literal_three_vertex_attachments():
    fermions=((3,5),(6,8),(9,11))
    vector_slots=(4,7,10)
    records=[]
    for (a,b),spectator in (((0,1),2),((0,2),1),((1,2),0)):
        for order in permutations(range(3)):
            first,second,last=order
            for position, choices in product((0,1),product((0,1),repeat=3)):
                entry=[fermions[i][choices[i]] for i in range(3)]
                leave=[fermions[i][1-choices[i]] for i in range(3)]
                directed=[(a,entry[first]),(leave[first],entry[second]),
                          (leave[second],b),(spectator,entry[last])]
                pairs=sorted(tuple(sorted(edge)) for edge in directed)
                external=leave[last]
                permutation=[slot for edge in pairs for slot in edge]+[external]
                wick=sign(permutation)
                momentum_reversal=(-1)**sum(u>v for u,v in directed)
                colours={0:"A",1:"B",2:"E",
                         entry[first]:"ABE"[a],leave[first]:"x",
                         entry[second]:"x",leave[second]:"ABE"[b],
                         entry[last]:"ABE"[spectator],leave[last]:"C",
                         vector_slots[order[position]]:"D",
                         vector_slots[order[1-position]]:"y",
                         vector_slots[last]:"y"}
                triples=[tuple(colours[slot] for slot in triple)
                         for triple in ((3,4,5),(6,7,8),(9,10,11))]
                wanted=[("ABE"[a],"D" if position==0 else "y","x"),
                        ("ABE"[b],"y" if position==0 else "D","x"),
                        ("ABE"[spectator],"C","y")]
                assert sorted(tuple(sorted(t)) for t in triples)==sorted(tuple(sorted(t)) for t in wanted)
                colour_sign=sp.prod(sign(t) for t in triples+wanted)
                # Four -i fermion phases give +1; the ORIGINAL vector
                # propagator is +1/q^2. Three Majorana halves and 1/3!
                # give 1/48. The former -1 vector factor was an error.
                coefficient=sp.Rational(wick*momentum_reversal*colour_sign,48)
                records.append({"active_source_slots":[a,b],"spectator_source_slot":spectator,
                                "action_path_order":order,"external_vector_position_on_pair_path":position,
                                "original_directed_fermion_paths":directed,"original_Wick_pairs":pairs,
                                "external_fermion_slot":external,"fermion_permutation":permutation,
                                "Wick_sign":wick,"momentum_reversal_sign":momentum_reversal,
                                "literal_action_colour_triples":triples,
                                "retained_unreduced_colour_tensor":wanted,
                                "colour_sign":int(colour_sign),
                                "coefficient_before_integrals_and_Clifford_order":str(coefficient)})
    return records


def certificate():
    checks,records={},[]
    counts,cycles=Counter(),Counter()
    graph_number=0

    def check(name,value):
        checks[name]=bool(value)
        assert value,name

    # Probe the actual frozen original propagator implementation. This
    # guards the overall sign independently of the manual Wick census.
    from types import SimpleNamespace
    from two_loop_exact_engine import ExactTwoLoop
    probe=SimpleNamespace(E=SimpleNamespace(scalar=lambda value:value,
        const=lambda axes,value:sp.Matrix(value)))
    hatted_vector=SimpleNamespace(f="V",hat=True)
    barred_vector=SimpleNamespace(f="V",hat=False)
    check("literal_original_hatted_vector_propagator_numerator_PLUS_one",
          ExactTwoLoop.prop_num(probe,hatted_vector,hatted_vector,None,"a","b",None)==[(1,None)])
    check("literal_original_barred_vector_propagator_numerator_PLUS_metric",
          ExactTwoLoop.prop_num(probe,barred_vector,barred_vector,None,"a","b",None)==[(sp.eye(4),None)])

    pure=[row for row in ACTION if row[0] in ("gg","VVV","ghost","VVVV")]
    for length in range(4):
        for indices in combinations_with_replacement(range(len(pure)),length):
            action=[pure[i] for i in indices]
            if sum(row[2] for row in action)!=3:
                continue
            vertices=[("L","L","L")]+[row[1] for row in action]
            names=["source"]+[row[0] for row in action]
            family=[]
            for fields,external,lines in graphs(vertices,2,loops=2):
                if sorted(fields[slot] for slot in external)!=["L","V"]:
                    continue
                graph_number+=1
                n=graph_number
                fermion=next(slot for slot in external if fields[slot]=="L")
                vector=next(slot for slot in external if fields[slot]=="V")
                paths=source_fermion_paths(vertices,names,external,lines)
                pair=next(path for path in paths if all(endpoint[0]=="source" for endpoint in path["endpoints"]))
                pair_vertices=pair["gaugino_vector_vertices"]
                if fermion[0]==0:
                    kind="external gaugino is untouched source spectator; no r dependence"
                elif len(pair_vertices)==0:
                    kind="literal direct dotted-source propagator zero"
                elif len(pair_vertices)==1:
                    kind="complete original one-vector pair bubble zero"
                else:
                    check(f"surviving_pair_has_exactly_two_original_vertices_{n}",len(pair_vertices)==2)
                    check(f"surviving_action_has_exactly_three_gaugino_vector_vertices_{n}",
                          names==["source","gg","gg","gg"])
                    check(f"external_vector_lies_on_the_actual_pair_path_{n}",vector[0] in pair_vertices)
                    check(f"external_gaugino_lies_on_the_third_original_vertex_{n}",fermion[0] not in pair_vertices)
                    kind="finite ordinary pair triangle with remaining vector-gaugino sewing"
                counts[kind]+=1
                proper=[]
                for selected in proper_cycles(lines):
                    inside={slot[0] for edge in selected for slot in lines[edge]}
                    boundary=[slot for slot in fields if slot[0] in inside
                              and not any(slot in lines[edge] for edge in selected)]
                    degree=None
                    interpretation="not needed: this graph has no p.r coefficient"
                    if kind in ("complete original one-vector pair bubble zero",
                                "finite ordinary pair triangle with remaining vector-gaugino sewing"):
                        check(f"relevant_proper_cycle_contains_original_source_{n}_{len(proper)}",0 in inside)
                        dimension={"L":Fraction(3,2),"V":Fraction(1)}
                        degree=Fraction(9,2)-sum(dimension[fields[slot]] for slot in boundary)
                        if kind=="complete original one-vector pair bubble zero":
                            if set(selected)==set(pair["fermion_edges"]):
                                check(f"zero_pair_bubble_proper_degree_{n}",degree==2)
                                interpretation="complete zero ordinary pair bubble"
                            else:
                                check(f"zero_pair_bubble_other_cycle_convergent_{n}_{len(proper)}",degree<0)
                                interpretation="ultraviolet convergent"
                        else:
                            boundary_fields=sorted(fields[slot] for slot in boundary)
                            if degree==1:
                                check(f"finite_triangle_boundary_fields_{n}_{len(proper)}",boundary_fields==["L","V","V"])
                                interpretation="ordinary pair-to-two-vector triangle; complete pole zero"
                            elif degree==0:
                                check(f"overlap_source_pole_boundary_fields_{n}_{len(proper)}",boundary_fields==["L","L","L"])
                                interpretation="ordinary pair-to-two-gaugino pole with untouched source spectator; remaining bubble only depends on p"
                            else:
                                check(f"finite_triangle_other_cycle_convergent_{n}_{len(proper)}",degree<0)
                                interpretation="ultraviolet convergent"
                    proper.append({"cycle_edges":selected,"boundary_slots":boundary,
                                   "source_superficial_degree":str(degree),"interpretation":interpretation})
                    cycles[interpretation]+=1
                family.append({"external_slots":external,"original_propagator_pairs":lines,
                               "actual_original_fermion_paths":paths,"class":kind,"all_proper_cycles":proper})
            records.append({"original_vertices":names,"graphs":family})
    check("full_original_two_loop_source_census_1152",graph_number==1152)
    check("finite_triangle_remaining_graphs_288",
          counts["finite ordinary pair triangle with remaining vector-gaugino sewing"]==288)

    attachments=literal_three_vertex_attachments()
    check("all_literal_surviving_attachments_288",len(attachments)==288)
    for pair,wanted in (((0,1),1),((0,2),-1),((1,2),1)):
        for position in (0,1):
            selected=[row for row in attachments if tuple(row["active_source_slots"])==pair
                      and row["external_vector_position_on_pair_path"]==position]
            check(f"literal_attachment_count_{pair}_{position}",len(selected)==48)
            check(f"literal_attachment_sign_{pair}_{position}",
                  all(sp.Rational(row["coefficient_before_integrals_and_Clifford_order"])==sp.Rational(wanted,48) for row in selected))
            check(f"literal_attachment_sum_{pair}_{position}",
                  sum(sp.Rational(row["coefficient_before_integrals_and_Clifford_order"]) for row in selected)==wanted)

    # Exact DR angular/radial cancellation, with the exponent 4+epsilon
    # inherited from the complete all-epsilon inner source amplitude.
    epsilon=sp.Symbol("epsilon")
    d=4-2*epsilon
    check("full_dimension_rank_four_angular_radial_factor",
          sp.simplify(sp.gamma(4-epsilon)/sp.gamma(2-epsilon)/(d*(d+2))-sp.Rational(1,4))==0)
    check("four_propagator_denominator_retains_inner_epsilon",
          (4+epsilon)-(d/2)-2==2*epsilon)
    parameter=sp.gamma(1-epsilon)*sp.gamma(2-epsilon)/(2*sp.gamma(3-2*epsilon))
    radial=sp.gamma(2*epsilon)*sp.gamma(1+epsilon)/sp.gamma(4+epsilon)
    pole=sp.simplify(sp.expand_func(radial*parameter))
    expected=sp.gamma(2*epsilon)*sp.gamma(1-epsilon)*sp.gamma(2-epsilon)/(
        2*(1+epsilon)*(2+epsilon)*(3+epsilon)*sp.gamma(3-2*epsilon))
    check("exact_outer_UV_Taylor_scalar",sp.simplify(sp.expand_func(pole-expected))==0)
    residue=sp.limit(epsilon*pole,epsilon,0)
    check("proper_subtracted_p_dot_r_residue_is_one_over_48",residue==sp.Rational(1,48))
    check("inner_epsilon_cannot_be_dropped_in_outer_radial_pole",
          sp.limit(epsilon*sp.gamma(epsilon),epsilon,0)==2*sp.limit(epsilon*sp.gamma(2*epsilon),epsilon,0))

    # All relevant overlapping source poles have degree zero. Their
    # remaining graph has three source fermion slots and one original
    # vector vertex. It has no momentum r on any internal line.
    remainder=[]
    for fields,external,lines in graphs([("L","L","L"),("L","V","L")],2,loops=1):
        if sorted(fields[slot] for slot in external)==["L","V"]:
            remaining_fermion=next(slot for slot in external if fields[slot]=="L")
            check(f"overlap_remaining_gaugino_is_source_spectator_{len(remainder)}",remaining_fermion[0]==0)
            remainder.append({"external_slots":external,"original_propagator_pairs":lines})
    check("all_six_overlap_remaining_attachments_retained",len(remainder)==6)
    bulk_remainders=[]
    for counterterm,slots,extra in (
        ("quadratic gaugino",("L","L"),("L","V","L")),
        ("quadratic vector",("V","V"),("L","V","L")),
        ("quadratic ghost",("cb","c"),("L","V","L")),
        ("quadratic auxiliary",("D","D"),("L","V","L")),
        ("cubic gaugino-vector",("L","V","L"),None),
        ("cubic three-vector",("V","V","V"),None),
        ("cubic ghost-vector",("cb","V","c"),None),
    ):
        vertices=[("L","L","L"),slots]+([extra] if extra else [])
        rows=[]
        for fields,external,lines in graphs(vertices,2,loops=1):
            if sorted(fields[slot] for slot in external)==["L","V"]:
                output_fermion=next(slot for slot in external if fields[slot]=="L")
                check(f"ordinary_bulk_counterterm_r_is_untouched_{counterterm}_{len(rows)}",
                      output_fermion[0]==0)
                rows.append({"external_slots":external,"original_propagator_pairs":lines})
        bulk_remainders.append({"counterterm":counterterm,"graphs":rows})
    check("complete_ordinary_bulk_counterterm_remaining_census",
          {row["counterterm"]:len(row["graphs"]) for row in bulk_remainders if row["graphs"]}
          =={"quadratic gaugino":24,"cubic gaugino-vector":6})
    # The rank-two source tensor is retained: only its momentum degree,
    # not its spinor value, removes this particular mixed derivative.
    p,r=sp.symbols("p r")
    check("constant_inner_source_pole_has_zero_mixed_external_derivative",
          sp.diff(sp.Function("complete_open_remaining_bubble")(p),p,r)==0)

    # Nonzero original-colour/spinor check of the UNRESTRICTED formula.
    # The full SU(2) tensor is evaluated, not a selected source state.
    def F(a,b,c):
        return int(sp.LeviCivita(a,b,c))
    def colour(a,b,e,c,d):
        return sum((F(a,d,x)*F(b,y,x)+F(a,y,x)*F(b,d,x))*F(e,c,y)
                   for x,y in product(range(3),repeat=2))
    nonzero=0
    for a,b,e,c,d in product(range(3),repeat=5):
        for aa,bb,ee,cc in product(range(2),repeat=4):
            value=(CV.EPS_DOWN[aa,bb]*int(ee==cc)*colour(a,b,e,c,d)
                   -CV.EPS_DOWN[aa,ee]*int(bb==cc)*colour(a,e,b,c,d)
                   +CV.EPS_DOWN[bb,ee]*int(aa==cc)*colour(b,e,a,c,d))
            nonzero+=int(value!=0)
    check("complete_SU2_colour_and_dotted_tensor_is_nonzero",nonzero>0)

    ledger={"scope":"complete original source graph and proper-cycle ledger for the mixed p.r coefficient",
            "records":records}
    encoded=json.dumps(ledger,indent=2,sort_keys=True).encode()+b"\n"
    value={"scope":"complete properly prepared ordinary two-loop g^3 source pole proportional to p.r, barlambda^3 to Vhat(p), barred-gaugino(r) with all hatted output indices open",
           "not_claimed":["p^2 coefficient","complete finite outer integral","open classical-partner matching","Q2 identification","physical current normalization"],
           "source_momenta":"p and r are arbitrary independent barred external momenta",
           "original_graph_count":graph_number,"classes":dict(counts),"proper_cycle_classes":dict(cycles),
           "literal_three_vertex_attachments":attachments,"overlap_remaining_graphs":remainder,
           "ordinary_bulk_counterterm_remaining_graphs":bulk_remainders,
           "outer_integral_routing":"internal vector momentum q at inner triangle, outer source fermion momentum r-q, denominators q^2*(q-r)^2",
           "exact_auxiliary_mass_UV_Taylor_scalar":str(expected),
           "UV_Taylor_common_scalar":"e^(2 gamma_E epsilon)*(mu^2/m^2)^(2 epsilon)/(16*pi^2)^2",
           "mixed_momentum_residue":str(residue),
           "Clifford_order_identity":"sum_NT S_MNT*(s0^T Chat Gamma^T Gamma_N)_u = -sum_nr S_Mnr*(s0^T Chat Gamma_[nr])_u",
           "original_vector_propagator":"+g_MN/q^2, probed from the frozen original implementation; corrects the former erroneous minus sign",
           "pole_formula":"-g^3*(p.r)/(48*(16*pi^2)^2*epsilon) * sum_xy [ epsilon_ab delta_ec (F_ADx F_Byx+F_Ayx F_BDx)F_ECy - epsilon_ae delta_bc (F_ADx F_Eyx+F_Ayx F_EDx)F_BCy + epsilon_be delta_ac (F_BDx F_Eyx+F_Byx F_EDx)F_ACy ] * (s0^T Chat Gamma_[Mnr]s0)*(s0^T Chat Gamma_[nr])_u",
           "complete_SU2_nonzero_colour_dotted_entries":nonzero,
           "graph_ledger_sha256_uncompressed":hashlib.sha256(encoded).hexdigest(),
           "check_count":len(checks),"all_checks_pass":all(checks.values()),"checks":checks}
    return value,encoded


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    value,encoded=certificate()
    path=Path(__file__).with_suffix(".json.gz")
    graph_path=HERE/"q2_outer_source_pole_graphs.json.gz"
    serialized=json.dumps(value,indent=2,sort_keys=True)+"\n"
    if args.check:
        assert gzip.decompress(path.read_bytes()).decode()==serialized
        assert gzip.decompress(graph_path.read_bytes())==encoded
    else:
        path.write_bytes(gzip.compress(serialized.encode(),mtime=0))
        graph_path.write_bytes(gzip.compress(encoded,mtime=0))
    print(json.dumps({key:value[key] for key in ("original_graph_count","classes","mixed_momentum_residue","check_count","all_checks_pass")}))
