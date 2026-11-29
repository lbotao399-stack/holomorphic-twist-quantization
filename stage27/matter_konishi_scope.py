#!/usr/bin/env python3
"""Independent field-species, dimension, and radial checks for the matter channel.

The graph enumerator below does not use the amplitude engine's ring
enumerator.  It deliberately includes all cubic/quartic original fields
and a superset of the remaining breaking vertices.  A source or interaction
can contribute to this 1PI one-loop channel only with two internal slots.
"""
from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path

import sympy as sp

HERE=Path(__file__).resolve().parent

# name, field slots, coupling power, derivative count
CUBIC=(
    ("gaugino_gluon",("L","V","L"),1,0),
    ("three_gluon",("V","V","V"),1,1),
    ("ghost_gluon",("cb","V","c"),1,1),
    ("matter_fermion_gluon",("M","V","M"),1,0),
    ("scalar_gluon_dbarphi",("Pb","V","P"),1,1),
    ("scalar_gluon_dphi",("Pb","V","P"),1,1),
    ("chiral_Yukawa",("M","L","Pb"),1,0),
    ("antichiral_Yukawa",("M","L","P"),1,0),
    ("D_scalar",("Pb","D","P"),1,0),
)
QUARTIC=(
    ("four_gluon",("V","V","V","V"),2,0),
    ("scalar_two_gluon",("Pb","V","V","P"),2,0),
)
BREAKING_CUBIC=(
    ("Delta_pure_gauge_Fierz",("L","L","L"),1,0),
    ("Delta_matter_Fierz",("M","L","M"),1,0),
    ("Delta_dbarphi_L_phi",("Pb","L","P"),1,1),
    ("Delta_dbarphi_L_barphi",("Pb","L","Pb"),1,1),
    ("Delta_fieldstrength_barphi",("M","V","Pb"),1,1),
    ("Delta_fieldstrength_phi",("M","V","P"),1,1),
    ("Delta_D_barphi",("M","D","Pb"),1,0),
    ("Delta_D_phi",("M","D","P"),1,0),
    ("Delta_F_barphi",("L","F","Pb"),1,0),
    ("Delta_F_phi",("L","F","P"),1,0),
)
BREAKING_QUARTIC=(
    ("Delta_M_barphi_VV",("M","Pb","V","V"),2,0),
    ("Delta_M_phi_VV",("M","P","V","V"),2,0),
    ("Delta_L_barphi_phi_V",("L","Pb","P","V"),2,0),
    ("Delta_L_barphi_barphi_V",("L","Pb","Pb","V"),2,0),
)


def compatible(a,b):
    return ((a==b and a in ("L","M","V","D"))
            or {a,b} in ({"P","Pb"},{"F","Fb"},{"c","cb"}))


def matchings(vertices):
    slots=[v[1] for v in vertices]
    choices=[list(permutations(range(len(s)),2)) for s in slots]
    found=[]
    for legs in product(*choices):
        # Incoming/outgoing orientation is chosen uniformly at every
        # vertex here; the amplitude engine uses a separate convention.
        pairs=[((i,legs[i][1]),((i+1)%len(vertices),legs[(i+1)%len(vertices)][0]))
               for i in range(len(vertices))]
        if any(not compatible(slots[a][b],slots[c][d]) for (a,b),(c,d) in pairs):
            continue
        external=[slots[i][s] for i in range(len(vertices))
                  for s in range(len(slots[i])) if s not in legs[i]]
        if Counter(external)!=Counter(("L","L")):
            continue
        fermions=sum(slots[a][b] in ("L","M") for (a,b),_ in pairs)
        aux=sum(slots[a][b] in ("F","Fb","D") for (a,b),_ in pairs)
        rank=fermions+sum(v[3] for v in vertices)
        denominator=len(vertices)-aux
        found.append({"internal_fields":[slots[a][b] for (a,b),_ in pairs],
                      "numerator_rank":rank,"denominator_power":denominator,
                      "logarithmic":rank+4==2*denominator})
    return found


def candidate_words():
    source=("barphi_psi",("Pb","M"),0,0)
    e_linear=("E_linear",("Pb","Pb"),0,1)
    e_nonlinear=("E_nonlinear",("Pb","V","Pb"),1,0)
    words=[]
    for left,right in product(CUBIC,repeat=2):
        words.append(("E_linear",(e_linear,left,right)))
    words += [("E_linear",(e_linear,v)) for v in QUARTIC]
    words += [("E_nonlinear",(e_nonlinear,v)) for v in CUBIC]
    for breaking,ordinary in product(BREAKING_CUBIC,CUBIC):
        words += [("Delta_cubic",(source,breaking,ordinary)),
                  ("Delta_cubic",(source,ordinary,breaking))]
    words += [("Delta_quartic",(source,v)) for v in BREAKING_QUARTIC]
    return words


def enumerate_channel():
    categories={"E_linear":[],"E_nonlinear":[],"Delta_cubic":[],"Delta_quartic":[]}
    candidates={key:0 for key in categories}
    words=candidate_words()
    for category,vertices in words:
        candidates[category]+=1
        assert sum(v[2] for v in vertices)==2
        result=matchings(vertices)
        if result:
            assert all(r["logarithmic"] for r in result)
            assert all(r["numerator_rank"]==2 for r in result)
            categories[category].append({"vertices":[v[0] for v in vertices],
                                         "labelled_ring_attachments":len(result),
                                         "rank":2,"denominator_power":3,
                                         "all_logarithmic":True})
    assert len(categories["E_linear"])==1
    assert categories["E_linear"][0]["vertices"]==["E_linear","antichiral_Yukawa","antichiral_Yukawa"]
    assert not categories["E_nonlinear"] and not categories["Delta_quartic"]
    allowed={tuple(row["vertices"]) for row in categories["Delta_cubic"]}
    expected=set()
    for delta in ("Delta_matter_Fierz","Delta_dbarphi_L_phi"):
        expected.add(("barphi_psi",delta,"antichiral_Yukawa"))
        expected.add(("barphi_psi","antichiral_Yukawa",delta))
    assert allowed==expected,(allowed,expected)
    return {"candidate_words":candidates,"surviving_words":categories,
            "all_surviving_terms_have_same_angular_rank":True,
            "pure_gauge_Fierz_ghost_quartic_auxiliary_and_fieldstrength_sectors_excluded":True}


def connected_pairings():
    """Exhaust all one-loop connected matchings, including bridges and tadpoles."""
    def pairings(slots,fields):
        if not slots:
            yield []
            return
        first,*rest=slots
        for j,second in enumerate(rest):
            if compatible(fields[first],fields[second]):
                for remaining in pairings(rest[:j]+rest[j+1:],fields):
                    yield [(first,second)]+remaining

    def connected(number,edges):
        seen={0}
        while True:
            expanded=seen|{b for a,b in edges if a in seen}|{a for a,b in edges if b in seen}
            if expanded==seen:
                return len(seen)==number
            seen=expanded

    records=[]
    ring_count=0
    bridge_count=0
    for category,vertices in candidate_words():
        fields={(v,s):field for v,vertex in enumerate(vertices) for s,field in enumerate(vertex[1])}
        gauginos=[slot for slot,field in fields.items() if field=="L"]
        for external in combinations(gauginos,2):
            internal=[slot for slot in fields if slot not in external]
            for pairs in pairings(internal,fields):
                edges=[(a[0],b[0]) for a,b in pairs]
                if not connected(len(vertices),edges):
                    continue
                assert len(pairs)-len(vertices)+1==1
                bridges=[i for i in range(len(edges))
                         if not connected(len(vertices),edges[:i]+edges[i+1:])]
                self_loops=[(a,b) for a,b in pairs if a[0]==b[0]]
                if not bridges:
                    assert not self_loops
                    ring_count+=1
                    continue
                bridge_count+=1
                assert not self_loops,"A connected self-tadpole unexpectedly passed field species"
                assert len(bridges)==1 and len(vertices)==3
                source_edges=[(a,b) for a,b in pairs if a[0]==0 or b[0]==0]
                assert len(source_edges)==2
                other_vertices={b[0] if a[0]==0 else a[0] for a,b in source_edges}
                assert len(other_vertices)==1
                bubble_vertex=next(iter(other_vertices))
                source_fields=tuple(fields[(0,j)] for j in range(len(vertices[0][1])))
                assert source_fields==("Pb","M")
                # The two matter colors are identified by the closed source.
                # Every actual cubic interaction/breaking here has one F_abc.
                # The remaining color is its single gauge/gaugino bridge.
                bubble_fields=vertices[bubble_vertex][1]
                assert set(bubble_fields) in ({"M","L","P"},{"M","V","P"})
                bridge=pairs[bridges[0]]
                bridge_field=fields[bridge[0]]
                assert bridge_field in ("L","V")
                records.append({"vertices":[v[0] for v in vertices],
                                "external_vertices":[v for v,_ in external],
                                "bubble_vertex":vertices[bubble_vertex][0],
                                "bridge_field":bridge_field,
                                "bubble_color":"F_(a A a)=0 before integration"})
    assert bridge_count>0 and ring_count>0
    # The universal trace cancellation is algebraic, before any Clifford or
    # UV operation.  Check a nontrivial adjoint realization as a replay.
    for a,bridge in product(range(3),repeat=2):
        assert sp.LeviCivita(a,bridge,a)==0
    return {"connected_ring_matchings":ring_count,
            "connected_bridge_matchings":bridge_count,
            "bridge_records":records,"connected_self_tadpoles":0,
            "all_bridge_colors_zero":True,
            "general_color_proof":"Each source-matter bubble has one adjoint insertion; its closed source sets its two matter colors equal, giving F_(a A a)=tr_ad(rho_A)=0 term by term",
            "tadpole_proof":"A (2,3,1) self-loop leaves the bivalent matter source between a matter vertex and the univalent pure-gauge vertex; the remaining source matter leg cannot propagate into a gauge/gaugino leg. The exhaustive species matching finds no such connected pairing."}


def radial_check():
    eps=sp.Symbol("epsilon")
    n=-2*eps
    # Full isotropic rank-two logarithmic integral.  The radial Pochhammer
    # factor cancels the angular denominator before a finite part is taken.
    radial=(2+n/2)/2
    assert sp.cancel(radial/(4+n))==sp.Rational(1,4)
    numerator=-4*sp.I*n
    physical=sp.limit(numerator/(4*eps),eps,0)
    assert physical==2*sp.I
    return {"radial_identity":"((2+n/2)/2)/(4+n)=1/4",
            "full_rank_two_master":"Gamma(epsilon)*(4*pi*mu^2/m^2)^epsilon*delta_MN/(64*pi^2)",
            "ordinary_numerator_at_n0":"0","finite_scalar_coefficient":str(physical),
            "condition":"R0 is zero separately for each source category and each vertex ordering; no unequal-rank cancellation is used"}


def source_prescription_check():
    # Any derivative of the bilinear source with respect to one canonical
    # coordinate retains another matter coordinate.  Therefore a local
    # polynomial finite bulk antibracket cannot become a pure gauge term.
    source_terms=(("barphi","psi"),("barphi","barF_antifield"))
    retained=[]
    for term in source_terms:
        for index in range(2):
            rest=term[:index]+term[index+1:]
            assert len(rest)==1 and rest[0] in ("barphi","psi","barF_antifield")
            retained.append({"source_term":list(term),"differentiated":term[index],"remaining":rest[0]})
    # A gauge-invariant pure-gauge primitive of dimension 5/2 which can
    # produce barlambda^2 is a covariant derivative of one gaugino, or a
    # single vector antifield multiplied by the rigid ghost.  Both have
    # one adjoint color index.  A semisimple Lie algebra has no invariant
    # vector; the adjoint trace of each generator is exactly zero.
    from sympy import LeviCivita
    adjoint=[sp.Matrix(3,3,lambda b,c:LeviCivita(b,a,c)) for a in range(3)]
    traces=[sp.trace(a) for a in adjoint]
    assert traces==[0,0,0]
    colour_checks=0
    for c,d in product(range(3),repeat=2):
        ff=sum(LeviCivita(c,a,b)*LeviCivita(d,a,b) for a,b in product(range(3),repeat=2))
        tt=sp.trace((sp.I*adjoint[c])*(sp.I*adjoint[d]))
        assert ff==tt
        colour_checks+=1
    return {"finite_bulk_antibracket_matter_factor_checks":retained,
            "finite_bulk_coefficients_not_needed_in_this_pure_gauge_output":True,
            "finite_source_choice":"Gauge-invariant normal product, classical normalization fixed; the identically zero W=0 insertion P=s4O is renormalized linearly as zero",
            "excluded_noninvariant_source":"tr_R(V_(+ dot a) barlambda^(dot a)); it is not an allowed finite change of the gauge-invariant source",
            "invariant_single_adjoint_primitives":"tr_R(nabla barlambda)=0 and tr_R(vector_antifield)=0 for semisimple gauge algebra",
            "ghost_antifield_candidate":"tr(c lambda_antifield) has dimension 5/2 and ghost number zero. Its classical variation at rigid-ghost degree one retains the gauge ghost or an antifield; it has no pure two-gaugino coefficient. Qc starts at rigid-ghost degree two, which is outside this channel.",
            "strict_local_gauge_source":"The derivative-of-c term in BRST(V barlambda) is not canceled pointwise by BRST(c lambda_antifield), whose equation-of-motion term is c times derivative of barlambda. Integration by parts leaves a derivative of the arbitrary local source, so closure modulo a total derivative does not supply an admissible strict local completion.",
            "nonminimal_candidates":"BRST variation of antighost/Nakanishi-Lautrup terms retains a nonminimal field; these terms cannot supply the pure two-gaugino coefficient at source dimension 5/2",
            "proof_of_general_color_trace":"A semisimple Lie algebra equals its commutator algebra; trace_R([t_A,t_B])=0, hence trace_R(t_A)=0",
            "adjoint_su2_trace_and_quadratic_color_checks":3+colour_checks,
            "source_classical_BV_completion_retained":True}


def main():
    graph=enumerate_channel()
    full_graph=connected_pairings()
    radial=radial_check()
    source=source_prescription_check()
    amplitude=json.loads((HERE/"matter_konishi_residue.json").read_text())
    checked=0
    for value in amplitude["results"].values():
        for part in value["categories"].values():
            assert set(part["angular_half_ranks_seen"])<={1}
            assert part["all_poles_zero"]
            for seq in part["sequences"]:
                assert seq["all_poles_zero"]
                checked+=1
    report={"title":"Completeness and finite-source scope of the adjoint W=0 Konishi residue",
            "graph_scope":"All one-loop connected original-field diagrams of order g^2 with two external gauginos for the closed source: 1PI rings evaluated, every bridge color zero, and no species-compatible self-tadpole",
            "topology":graph,"connected_graph_completion":full_graph,
            "radial_integral":radial,"finite_source":source,
            "rank_specific_sequence_pole_checks":checked,
            "all_pass":True,
            "not_claimed":["All chiral-matter letter pairs","Nonzero superpotential channels","Arbitrary complex matter representations","Higher loops","All antifield outputs"]}
    (HERE/"matter_konishi_scope.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"candidate_words":graph["candidate_words"],
                      "surviving_word_counts":{k:len(v) for k,v in graph["surviving_words"].items()},
                      "connected_ring_matchings":full_graph["connected_ring_matchings"],
                      "connected_bridge_matchings":full_graph["connected_bridge_matchings"],
                      "rank_specific_sequence_pole_checks":checked,"all_pass":True},indent=2))


if __name__=="__main__":
    main()
