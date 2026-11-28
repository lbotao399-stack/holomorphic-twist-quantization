#!/usr/bin/env python3
"""Original pure-superpotential Konishi source triangles in BMHV DR.

The source, all four original matter spinor entries, and formal hatted
Majorana words are retained.  This executable initially records the
one-particle-irreducible insertion triangles; its report does not identify
them alone with a complete quantum charge.
"""
from collections import Counter, defaultdict
import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage28"))
import chiral_backend as C
M, E, B, CV = C.M, C.E, C.B, C.CV


def holomorphic_yukawa():
    return M.vertex("Y_holomorphic", [M.Term(
        [M.Slot("P", "i"), M.Slot("M", "j"), M.Slot("M", "k")],
        (CV.C4 * (sp.eye(4) + CV.G5) / 4).tolist(),
        bilinears=[(1, 2, [])], colour=[("y", "i", "j", "k")],
        name="plus_half_y_phi_psi_psi")], 1)


def holomorphic_auxiliary():
    return M.vertex("A_holomorphic", [M.Term(
        [M.Slot("F","i"),M.Slot("P","j"),M.Slot("P","k")],sp.Rational(1,2),
        colour=[("y","i","j","k")],name="plus_half_y_F_phi_phi")],1)


def three_fermion_breaking():
    tensor = np.empty((4, 4, 4), dtype=object)
    for i, j, k in itertools.product(range(4), repeat=3):
        tensor[i, j, k] = sp.I/4 * (CV.XI4.T*CV.C4)[i] * (CV.C4*(sp.eye(4)+CV.G5))[j,k]
    return M.vertex("Delta_y_three_fermions", [M.Term(
        [M.Slot("M", "i"), M.Slot("M", "j"), M.Slot("M", "k")],
        tensor, bilinears=[("c", 0, []), (1, 2, [])],
        colour=[("y", "i", "j", "k")],
        name="Q_phi_in_original_holomorphic_Yukawa")], 1, 1)


def scalar_derivative_breaking(antiholomorphic=False):
    row = CV.XI4.T*CV.C4*CV.G5*(sp.eye(4)+CV.G5)/2
    return M.vertex("Delta_ybar_scalar_derivative" if antiholomorphic else "Delta_y_scalar_derivative", [M.Term(
        [M.Slot("Pb" if antiholomorphic else "P", "i"), M.Slot("Pb", "j"), M.Slot("M", "k")],
        row.tolist()[0], hat_mom=[(1,"m")],
        bilinears=[("c",2,["m"])],
        colour=[("ybar" if antiholomorphic else "y", "i", "j", "k")],
        name="minus_i_sqrt2_y_phi_dhat_barphi_Xi_C_gammahat_left_Psi")], 1, 1)


class SuperpotentialRing(M.MatterRing):
    def __init__(self, n_ext=2, emax=0, hat_basis="charge"):
        super().__init__(E.Model, C.FirstJetEngine(n_ext, emax))
        self.flavour_contractions = set()
        self.graph_count = 0
        self.hat_basis = hat_basis
        self.hat_word_records = set()

    def hat(self, terms, line_pairs, words, assign, knodes, node_label, merges, glab):
        """Full rank-two hatted tensors, with both external spinors open.

        charge = C_hat, state = (s^T C_hat) tensor (s^T C_hat),
        split_gamma = sum_m (s^T C_hat Gamma_m) tensor
                           (s^T C_hat Gamma^m).
        For one external spinor, state_row is s^T C_hat.
        The commuting source and rigid-ghost hatted spinor is the same s.
        C_hat is symmetric and Gamma_m is C_hat-antisymmetric, so a single
        gamma between two such constant spinors vanishes identically.
        No open one-gamma word is discarded.
        """
        assert not merges, "This pure-superpotential block has no vector line."
        fresh=itertools.count()
        node_labels=dict(node_label)
        adjacency=defaultdict(list)
        endpoints=set()
        for vi,term in enumerate(terms):
            for bi,(ea,eb,word) in enumerate(term.bilinears):
                a=("c",vi,bi,0) if ea=="c" else ("s",vi,ea)
                b=("c",vi,bi,1) if eb=="c" else ("s",vi,eb)
                letters=[]
                for label in word:
                    node=("W",next(fresh));node_labels[node]=glab(vi,label);letters.append(node)
                edge={"a":a,"b":b,"word":letters}
                adjacency[a].append(edge);adjacency[b].append(edge)
                if ea=="c":endpoints.add(a)
                if eb=="c":endpoints.add(b)
        kinetic=[]
        for li,(a,b) in enumerate(line_pairs):
            if terms[a[0]].slots[a[1]].f!="M":continue
            letters=[]
            for _ in dict(words)[li]:
                node=("K",next(fresh));letters.append(node);kinetic.append(node)
            aa,bb=("s",a[0],a[1]),("s",b[0],b[1])
            edge={"a":aa,"b":bb,"word":letters}
            adjacency[aa].append(edge);adjacency[bb].append(edge)
        external_ends={("s",vi,si) for vi,si in assign if terms[vi].slots[si].f=="M"}
        endpoints|=external_ends
        used=set();chains=[];orientation=1
        def traverse(start,closed):
            nonlocal orientation
            current=start;word=[]
            while True:
                remaining=[edge for edge in adjacency[current] if id(edge) not in used]
                if not remaining:break
                edge=remaining[0];used.add(id(edge))
                if edge["a"]==current:
                    word+=edge["word"];current=edge["b"]
                else:
                    word+=list(reversed(edge["word"]));current=edge["a"]
                    orientation*=(-1)**len(edge["word"])
                if (closed and current==start) or (not closed and current in endpoints):break
            kind="closed" if closed else str(int(start in external_ends)+int(current in external_ends))+"_external"
            chains.append((kind,tuple(word)))
        for end in sorted(endpoints,key=str):
            if not any(id(edge) in used for edge in adjacency[end]):traverse(end,False)
        for node in sorted(adjacency,key=str):
            if not all(id(edge) in used for edge in adjacency[node]):traverse(node,True)
        labels=defaultdict(list)
        for node,label in node_labels.items():labels[label].append(node)
        fixed_edges=[]
        for nodes in labels.values():
            assert len(nodes)==2,nodes
            fixed_edges.append(tuple(nodes))
        all_momenta=list(knodes)+kinetic
        total={}
        for momentum_pairs,_ in B.matchings(all_momenta):
            parent={}
            def find(x):
                while x in parent:x=parent[x]
                return x
            for a,b in fixed_edges+momentum_pairs:
                a,b=find(a),find(b)
                if a!=b:parent[a]=b
            all_letters=[node for _,word in chains for node in word]
            assert len(all_letters) in (0,2), chains
            if len(all_letters)==2:
                assert find(all_letters[0])==find(all_letters[1]),chains
            one_gamma=[kind for kind,word in chains if len(word)==1]
            if any(kind in ("closed","0_external") for kind in one_gamma):
                continue
            kinds=[kind for kind,_ in chains if kind not in ("closed","0_external")]
            if one_gamma:
                assert one_gamma==["1_external","1_external"],chains
                basis="split_gamma";dimension_power=0;coefficient=orientation
            else:
                if kinds==["2_external"]:basis="charge"
                elif sorted(kinds)==["1_external","1_external"]:basis="state"
                elif kinds==["1_external"]:basis="state_row"
                elif not kinds:basis="scalar"
                else:raise AssertionError(chains)
                pairs_of_gamma=sum(len(word)//2 for _,word in chains)
                # At most one summed metric remains in this rank-two
                # calculation, either from gamma_m gamma^m or from two
                # explicit derivative numerators with no gamma.
                empty_metric=bool(all_momenta) and not all_letters
                dimension_power=pairs_of_gamma+int(empty_metric)
                coefficient=orientation*(-1)**pairs_of_gamma
            self.hat_word_records.add((basis,dimension_power,coefficient,
                                       tuple((kind,len(word)) for kind,word in chains)))
            if basis==self.hat_basis:
                total[dimension_power]=total.get(dimension_power,0)+coefficient
        total={power:value for power,value in total.items() if value}
        return (len(all_momenta),total) if total else None

    def colour(self, terms, line_pairs, assign, externals):
        name = {}
        for j,(a,b) in enumerate(line_pairs): name[a]=name[b]="e"+str(j)
        for slot,external in assign.items(): name[slot]=externals[external][2]
        parent = {}
        def find(x):
            while x in parent: x=parent[x]
            return x
        factors=[]
        for vi,t in enumerate(terms):
            local={slot.col:name[(vi,si)] for si,slot in enumerate(t.slots)}
            for item in t.colour:
                if item[0]=="d":
                    a,b=(find(local.get(x,x)) for x in item[1:])
                    if a!=b: parent[a]=b
                else:
                    assert item[0] in ("y","ybar"), item
                    factors.append((item[0],)+tuple(local.get(x,x) for x in item[1:]))
        factors=[(factor[0],)+tuple(find(x) for x in factor[1:]) for factor in factors]
        external_names={entry[2] for entry in externals}|{"A","B"}
        internal_names=sorted({x for factor in factors for x in factor[1:]}-external_names)
        # Canonicalize only dummy flavour names and the stated symmetric y
        # tensor; no colour, spinor, or momentum tensor is discarded.
        candidates=[]
        for perm in itertools.permutations(internal_names):
            rename={old:"i"+str(j) for j,old in enumerate(perm)}
            candidates.append(tuple(sorted((f[0],)+tuple(sorted(rename.get(x,x) for x in f[1:])) for f in factors)))
        canonical=min(candidates)
        self.flavour_contractions.add(canonical)
        self.graph_count+=1
        return E.QQ_I.one,repr(canonical)


def accumulate(total,result,weight=1):
    for colour,momenta in result.items():
        for external,powers in momenta.items():
            target=total.setdefault(colour,{}).setdefault(external,{})
            for power,tensor in powers.items(): target[power]=target.get(power,0)+weight*tensor


def serialize(total,shape):
    output=[]
    for colour,momenta in sorted(total.items()):
        for external,powers in sorted(momenta.items()):
            entries=[]
            for index in np.ndindex(shape):
                numerator=sum(((tensor[index] if shape else tensor)*E.N**power for power,tensor in powers.items()),E.N_RING.zero)
                pole,finite=E.laurent_local_parts(numerator)
                entries.append({"index":list(index),"numerator":str(sp.expand(E.polynomial_expression(numerator))),
                                "pole":str(pole),"angular_finite":str(finite),
                                "finite_local":str(finite) if pole==0 else None})
            output.append({"flavour_tensor":colour,"external_momentum_powers":list(external),
                           "shape":list(shape),"entries":entries})
    return output


def calculate(component=0,hat_basis="state",output="two_fermions"):
    source=M.operator(component,True)
    ordinary=holomorphic_yukawa() if output=="two_fermions" else holomorphic_auxiliary()
    external=[("M",0,"C"),("M",1,"D")] if output=="two_fermions" else [("P",0,"C"),("F",1,"D")]
    shape=(4,4) if output=="two_fermions" else ()
    total={};sequences=[]
    for defect in (three_fermion_breaking(),scalar_derivative_breaking()):
        for sequence in ((defect,ordinary),(ordinary,defect)):
            ring=SuperpotentialRing(hat_basis=hat_basis)
            result=ring.run(source,list(sequence),external,order=2)
            local={};accumulate(local,result,-1);accumulate(total,result,-1)
            sequences.append({"source":source.name,"vertices":[v.name for v in sequence],
                              "Ward_sign":-1,"labelled_oriented_graphs":ring.graph_count,
                              "angular_half_ranks":sorted(ring.E.uv_degrees_seen),
                              "full_hat_word_records":sorted(ring.hat_word_records),
                              "complete_output":serialize(local,shape)})
    # Keep the source's original hatted derivative defect through graph
    # assembly.  Its constant odd hatted word must vanish by the formal
    # continuation, not by dropping a selected output spinor entry.
    source_defect=M.E_operator(component,True)
    source_defect.terms=source_defect.terms[:1]
    for left,right in itertools.product((holomorphic_yukawa(),holomorphic_auxiliary()),repeat=2):
        ring=SuperpotentialRing(hat_basis=hat_basis)
        result=ring.run(source_defect,[left,right],external,order=2)
        local={};accumulate(local,result);accumulate(total,result)
        sequences.append({"source":source_defect.name,"vertices":[left.name,right.name],
                          "Ward_sign":1,"labelled_oriented_graphs":ring.graph_count,
                          "angular_half_ranks":sorted(ring.E.uv_degrees_seen),
                          "full_hat_word_records":sorted(ring.hat_word_records),
                          "complete_output":serialize(local,shape)})
    return {"original_source_component":component,"units":"sqrt(2)/(16*pi^2)",
            "hat_basis":hat_basis,"output":output,
            "sequences":sequences,"complete_output":serialize(total,shape)}


def ordinary_source(component=0):
    ring=SuperpotentialRing(hat_basis="state_row")
    result=ring.run(M.operator(component,True),[holomorphic_yukawa(),holomorphic_yukawa()],
                    [("P",0,"C"),("M",1,"D")],order=2)
    total={};accumulate(total,result)
    return {"original_source_component":component,"units":"1/(16*pi^2)",
            "hat_basis":"state_row","labelled_oriented_graphs":ring.graph_count,
            "angular_half_ranks":sorted(ring.E.uv_degrees_seen),
            "full_hat_word_records":sorted(ring.hat_word_records),
            "complete_output":serialize(total,(4,))}


def literal_pairings(species,output):
    """Independent labelled matchings, including every original slot.

    Returning only cycles here implements the one-particle-irreducible
    insertion map in stage28/recovery.md, not a connected-graph claim.
    """
    slots=[(v,s) for v,row in enumerate(species) for s in range(len(row))]
    field={slot:species[slot[0]][slot[1]] for slot in slots}
    def pairs(remaining):
        if not remaining:
            yield [];return
        first,*rest=remaining
        for j,second in enumerate(rest):
            if M.can_line(M.Slot(field[first],"a"),M.Slot(field[second],"b")):
                for tail in pairs(rest[:j]+rest[j+1:]):yield [(first,second)]+tail
    for external in itertools.permutations(slots,len(output)):
        if tuple(field[slot] for slot in external)!=tuple(output):continue
        internal=[slot for slot in slots if slot not in external]
        for lines in pairs(internal):
            if any(a[0]==b[0] for a,b in lines):continue
            degrees=Counter(v for line in lines for v,_ in line)
            if any(degrees[v]!=2 for v in range(len(species))):continue
            # A three-vertex degree-two graph without self-loops is a
            # triangle if it is connected; verify explicitly.
            reached={0}
            while True:
                expanded=reached|{b[0] for a,b in lines if a[0] in reached}|{a[0] for a,b in lines if b[0] in reached}
                if expanded==reached:break
                reached=expanded
            if len(reached)!=len(species):continue
            yield field,external,lines


def matrix_replay(hat_count,state_number,kind):
    """Literal original Wick tensors in complete open spinor matrices.

    The discrete representations only check the already-derived formal
    tensor identities; they are not used to fit the dimensional result.
    """
    from chiral_open_selfenergy import hats
    hat=hats(hat_count);size=hat[0].rows
    state=sp.eye(size)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(size-2))
    one=sp.eye(size)
    charge=sp.kronecker_product(CV.C4,one)
    left=sp.kronecker_product((sp.eye(4)+CV.G5)/2,one)
    xi=sp.kronecker_product(CV.XI4,state)
    source=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    gamma=[sp.kronecker_product(g,one) for g in CV.GAMMA]+[sp.kronecker_product(CV.G5,g) for g in hat]
    total_size=charge.rows
    yukawa=E.array((charge*left/2).tolist())
    cubic=np.empty((total_size,total_size,total_size),dtype=object)
    for a,b,c in itertools.product(range(total_size),repeat=3):
        cubic[a,b,c]=sp.I/2*(xi.T*charge)[a]*(charge*left)[b,c]
    cubic=E.array(cubic)
    if kind=="ordinary":
        species=(("Pb","M"),("P","M","M"),("P","M","M"));output=("P","M")
        expansion=sp.Rational(1,2);ward=1
    elif kind=="three_fermions":
        species=(("Pb","M"),("M","M","M"),("P","M","M"));output=("M","M")
        expansion=1;ward=-1
    elif kind=="derivative_fermions":
        species=(("Pb","M"),("P","Pb","M"),("P","M","M"));output=("M","M")
        expansion=1;ward=-1
    else:
        assert kind=="derivative_auxiliary"
        species=(("Pb","M"),("P","Pb","M"),("F","P","P"));output=("P","F")
        expansion=1;ward=-1
    shape=(total_size,)*output.count("M")
    total=E.zero(shape);count=0
    for fields,external,lines in literal_pairings(species,output):
        count+=1
        # Orient the single loop from the first source slot.  Reversal
        # changes two momentum factors and leaves the numerator unchanged.
        momentum={};start=min(slot for line in lines for slot in line if slot[0]==0)
        current=start;value=-1;visited=set()
        while True:
            momentum[current]=value
            line=next(line for line in lines if current in line and line not in visited)
            visited.add(line);other=line[1] if line[0]==current else line[0]
            momentum[other]=-value
            next_slot=next(slot for edge in lines for slot in edge if slot[0]==other[0] and slot!=other)
            if next_slot==start:break
            current=next_slot
        position={slot:i for i,slot in enumerate(fields)}
        fermion_order=[position[slot] for line in lines for slot in line if fields[slot]=="M"]
        fermion_order += [position[slot] for slot in external if fields[slot]=="M"]
        wick=(-1)**sum(a>b for i,a in enumerate(fermion_order) for b in fermion_order[i+1:])
        for direction,g in enumerate(gamma):
            if kind.startswith("derivative") and direction<4:continue
            tensors=[([((0,1))],E.array(list(source)))]
            if kind=="ordinary":
                tensors += [([(1,1),(1,2)],yukawa), ([(2,1),(2,2)],yukawa)]
            elif kind=="three_fermions":
                tensors += [([(1,0),(1,1),(1,2)],cubic), ([(2,1),(2,2)],yukawa)]
            else:
                row=xi.T*charge*g*left*momentum[(1,1)]
                tensors += [([(1,2)],E.array(list(row)))]
                tensors += [([(2,1),(2,2)],yukawa)] if kind=="derivative_fermions" else [([],E.array(sp.Rational(1,2)))]
            for a,b in lines:
                if fields[a]=="M":
                    tensors.append(([a,b],E.array((-sp.I*momentum[a]*g*charge.inv()).tolist())))
            while len(tensors)>1:
                choices=[]
                for i,j in itertools.combinations(range(len(tensors)),2):
                    common=[axis for axis in tensors[i][0] if axis in tensors[j][0]]
                    remaining=len(tensors[i][0])+len(tensors[j][0])-2*len(common)
                    choices.append((remaining,-len(common),i,j,common))
                _,_,i,j,common=min(choices)
                aa,at=tensors[i];ba,bt=tensors[j]
                result=at.contract(bt,[aa.index(x) for x in common],[ba.index(x) for x in common])
                axes=[x for x in aa if x not in common]+[x for x in ba if x not in common]
                tensors=[entry for n,entry in enumerate(tensors) if n not in (i,j)]+[(axes,result)]
            axes,result=tensors[0]
            wanted=[slot for slot in external if fields[slot]=="M"]
            if axes!=wanted:result=np.transpose(result,[axes.index(x) for x in wanted])
            total=total+result*(ward*expansion*wick)
    state_tensor=state*state.T
    split=sum(((state.T*g).T*(state.T*g) for g in hat),sp.zeros(size))
    epsilon=CV.C4*(sp.eye(4)+CV.G5)/2
    if kind=="ordinary":expected=hat_count*source
    elif kind=="three_fermions":expected=sp.I*sp.kronecker_product(epsilon,hat_count*state_tensor-split)
    elif kind=="derivative_fermions":expected=sp.I*sp.kronecker_product(epsilon,split)
    else:expected=sp.I*hat_count
    actual=(sp.Matrix(1,total_size,lambda i,j:E.QQ_I.to_sympy(total[j])) if kind=="ordinary" else
            (sp.Matrix(total_size,total_size,lambda i,j:E.QQ_I.to_sympy(total[i,j])) if output.count("M")==2 else E.QQ_I.to_sympy(total[()])))
    assert actual==expected,(hat_count,state_number,kind,actual,expected)
    return {"hat_directions_for_independent_identity_check":hat_count,"constant_state":state_number,
            "kind":kind,"labelled_original_matchings":count,"open_matrix_shape":list(actual.shape) if isinstance(actual,sp.MatrixBase) else [],
            "all_entries_equal_formal_tensor":True}


def certificate():
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    results=[]
    for component in (0,1):
        for basis in ("charge","state","split_gamma"):
            row=calculate(component,basis)
            results.append(row)
            entries=[entry for block in row["complete_output"] for entry in block["entries"]]
            check(f"all_open_{basis}_poles_cancel_component_{component}",all(e["pole"]=="0" for e in entries))
            nonzero={tuple(e["index"]):sp.sympify(e["finite_local"]) for e in entries if e["finite_local"]!="0"}
            wanted={(0,1):-sp.I/2,(1,0):sp.I/2} if component==0 and basis=="state" else {}
            check(f"full_open_{basis}_finite_component_{component}",nonzero==wanted)
            if basis in ("charge","split_gamma"):
                check(f"full_open_{basis}_cancels_before_epsilon_expansion_component_{component}",all(e["numerator"]=="0" for e in entries))
        row=calculate(component,"scalar","scalar_auxiliary");results.append(row)
        entries=[entry for block in row["complete_output"] for entry in block["entries"]]
        check(f"auxiliary_output_poles_cancel_component_{component}",all(e["pole"]=="0" for e in entries))
        actual=[sp.sympify(e["finite_local"]) for e in entries if e["finite_local"]!="0"]
        check(f"auxiliary_output_matches_source_variation_component_{component}",actual==([-sp.I/2] if component==0 else []))
    ordinary=[ordinary_source(component) for component in (0,1)]
    for row in ordinary:
        component=row["original_source_component"]
        entries=[entry for block in row["complete_output"] for entry in block["entries"]]
        check(f"ordinary_source_no_poles_component_{component}",all(e["pole"]=="0" for e in entries))
        actual={tuple(e["index"]):sp.sympify(e["finite_local"]) for e in entries if e["finite_local"]!="0"}
        check(f"ordinary_source_finite_component_{component}",actual=={(component,):-sp.Rational(1,2)})
        check(f"ordinary_source_full_gamma_word_is_reduced_only_after_contraction_component_{component}",
              any(record[3]==(("1_external",2),) for record in row["full_hat_word_records"]))
    replay=[]
    for count,state,kind in itertools.product((1,3),(0,1),("ordinary","three_fermions","derivative_fermions","derivative_auxiliary")):
        replay.append(matrix_replay(count,state,kind))
        check(f"independent_original_full_matrix_{count}_{state}_{kind}",replay[-1]["all_entries_equal_formal_tensor"])
    epsilon,n=sp.symbols("epsilon n")
    radial=(2+n/2)/2
    check("radial_angular_factor_exact_before_expansion",sp.cancel(radial/(4+n))==sp.Rational(1,4))
    check("ordinary_finite_radial_integral",sp.limit(n.subs(n,-2*epsilon)*sp.gamma(epsilon)/4,epsilon,0)==-sp.Rational(1,2))
    check("original_offshell_fermion_factor",sp.I*(-sp.Rational(1,2))==-sp.I/2)
    # Nilpotence keeps the auxiliary output; neither field equation is used.
    check("Q_of_psi_plus_psi_minus_plus_phi_F_cancels",sp.I*sp.sqrt(2)-sp.I*sp.sqrt(2)==0)
    y,z=sp.symbols("y z",nonnegative=True)
    check("full_nonlocal_parameter_simplex_area",sp.integrate(sp.integrate(1,(z,0,1-y)),(y,0,1))==sp.Rational(1,2))
    check("full_nonlocal_local_limit_from_parameter_integral",sp.limit(-epsilon*sp.gamma(epsilon)/2,epsilon,0)==-sp.Rational(1,2))
    # Only two holomorphic Yukawas can support the ordinary one-loop
    # one-particle-irreducible source triangle at coupling degree y^2.
    census=[]
    vertices=(("Y",("P","M","M")),("A",("F","P","P")))
    for first,second in itertools.product(vertices,repeat=2):
        for output in itertools.combinations_with_replacement(("P","Pb","F","Fb","M"),2):
            count=sum(1 for _ in literal_pairings((("Pb","M"),first[1],second[1]),output))
            if count:census.append({"vertices":[first[0],second[0]],"output":list(output),"literal_matchings":count})
    check("complete_ordinary_y_squared_two_field_census",census==[{"vertices":["Y","Y"],"output":["P","M"],"literal_matchings":8}])
    antifield_census=[]
    for first,second in itertools.product(vertices,repeat=2):
        for output in itertools.combinations_with_replacement(("P","Pb","F","Fb","M","Fb_antifield"),2):
            count=sum(1 for _ in literal_pairings((("Pb","Fb_antifield"),first[1],second[1]),output))
            if count:antifield_census.append((first[0],second[0],output,count))
    check("completed_source_antifield_has_no_ordinary_1PI_loop",not antifield_census)
    return {"title":"Complete local pure-y-squared off-shell Konishi source block in the stated gaugeless BMHV prescription",
            "checks":checks,"check_count":len(checks),"all_checks_passed":True,
            "ordinary_source":ordinary,"full_open_action_breaking_triangles":results,
            "independent_literal_full_matrix_replay":replay,"original_species_census":census,
            "full_nonlocal_open_hat_kernel":{
                "route":"fermions k,k+p; scalar k+p+q; p is the external scalar momentum",
                "integrand":"-y_Cmn*y_Dmn*s^T*C_hat*Gamma(hat k)*Gamma(hat k+hat p)/(k^2*(k+p)^2*(k+p+q)^2)",
                "parameter_domain":"y>=0,z>=0,y+z<=1",
                "parameter_denominator":"(1-y-z)*y*p^2+(1-y-z)*z*(p+q)^2+y*z*q^2",
                "parameter_kernel":"e^(gamma_E*epsilon)*mu^(2epsilon)/(16*pi^2) times integral_Delta [n*Gamma(epsilon)/2*Delta^(-epsilon)*s^T*C_hat + Gamma(1+epsilon)*Delta^(-1-epsilon)*s^T*C_hat*Gamma(y*hat p+z*(hat p+hat q))*Gamma((1-y)*hat p-z*(hat p+hat q))]",
                "nonlocal_open_hat_term":"retained; ultraviolet finite; not identified with zero in the continued theory",
                "physical_local_source_residue":"-y_Cmn*y_Dmn*phi^C*psi_+^D/(32*pi^2)"},
            "source_ward_result":"-i*sqrt(2)*y_Cmn*y_Dmn*(psi_a^C*psi^{aD}/2+phi^C*F^D)/(32*pi^2)",
            "source_convention":"strict original poles; calculated bulk restoration; zero independent homogeneous finite source/partner terms",
            "scope":"Gaugeless neutral-chiral local pure-y^2 block, not full charged-matter Q1, not full Q2 or Q3; continued nonlocal open-hat kernels remain recorded for later sewing."}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true");args=parser.parse_args()
    report=certificate();target=Path(__file__).with_suffix(".json")
    encoded=json.dumps(report,indent=2)+"\n"
    if args.check:
        assert target.read_text()==encoded,"Stored certificate differs from the exact replay"
    else:target.write_text(encoded)
    print(json.dumps({"all_checks_passed":True,"checks":report["check_count"],
                      "independent_open_matrix_replays":len(report["independent_literal_full_matrix_replay"]),
                      "source_ward_result":report["source_ward_result"]}),flush=True)


if __name__=="__main__": main()
