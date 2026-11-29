#!/usr/bin/env python3
"""Original three-loop source family with arbitrary ordinary derivative words.

All twelve gauge/matter placements, full spinor outputs, complete hatted
momentum and the four nonzero proper forests are retained. Extra source
counterterms have scaleless cographs. Covariant connection-source vertices
and the other Ward inputs of physical Q3 are outside this calculation.
"""
from __future__ import annotations
import argparse
import ast
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp

EPSILON, LOG, RATIO = sp.symbols("epsilon log_p2_over_mu2 bar_p2_over_p2")
HERE = Path(__file__).resolve().parent


def blocks(order):
    out = [("bb", "np"), ("hh", "np"),
           ("bb", "momentum"), ("bh", "momentum"),
           ("hb", "momentum"), ("hh", "momentum")]
    if order:
        out += [("bb", "nr"), ("bh", "nr"), ("bb", "pr"), ("hb", "pr")]
    if order >= 2:
        out += [("bb", "double")]
    return tuple(out)


def placements():
    for left_length in range(3):
        for species in product("GM", repeat=2):
            yield "".join(species[:left_length]), "".join(species[left_length:])


def graph(left, right):
    edges, bubbles = [], []
    for side, word, endpoint in (("left", left, "C"), ("right", right, "D")):
        previous = "source"
        for index, species in enumerate(word):
            incoming, outgoing = f"{side}{index}in", f"{side}{index}out"
            edges.append((previous, incoming, "gaugino"))
            bubbles.append((len(edges), len(edges)+1))
            edges.extend(((incoming, outgoing, "gaugino" if species == "G" else "matter_fermion"),
                          (incoming, outgoing, "vector" if species == "G" else "scalar")))
            previous = outgoing
        edges.append((previous, endpoint, "gaugino"))
    edges.append(("C", "D", "vector"))
    return edges, bubbles


def connected(edges, vertices):
    reached = {next(iter(vertices))}
    while True:
        expanded = reached | {v for a, b, _ in edges if a in reached or b in reached for v in (a, b)}
        if expanded == reached:
            return reached == vertices
        reached = expanded


def graph_census(left, right):
    edges, bubbles = graph(left, right)
    all_vertices = {v for a,b,_ in edges for v in (a,b)}
    records = []
    for mask in range(1, 1 << len(edges)):
        labels = tuple(i for i in range(len(edges)) if mask & (1 << i))
        selected = [edges[i] for i in labels]
        vertices = {v for a, b, _ in selected for v in (a, b)}
        loops = len(selected)-len(vertices)+1
        if loops < 1 or not connected(selected, vertices):
            continue
        if any(not connected(selected[:j]+selected[j+1:], vertices) for j in range(len(selected))):
            continue
        degree = 4*loops-sum(1 if species in ("gaugino", "matter_fermion") else 2 for _,_,species in selected)
        source, proper = "source" in vertices, len(selected) != len(edges)
        record = {"edges": list(labels), "loops": loops,
                  "degree_without_derivative": degree,
                  "source_included": source, "proper": proper}
        if proper and source:
            assert vertices == all_vertices
            omitted = [i for i in range(len(edges)) if i not in labels]
            assert omitted
            # Contraction identifies all vertices. Every omitted original
            # massless edge is now a one-vertex tadpole, with polynomial CT.
            record.update({"spans_all_vertices":True,
                           "contracted_cograph_tadpole_edges":omitted,
                           "cograph_zero_in_massless_DR_for_all_local_derivative_counterterms":True})
        records.append(record)
    for derivative_order in (0,1):
        divergent = [r for r in records if r["proper"] and r["degree_without_derivative"]+derivative_order*int(r["source_included"]) >= 0]
        assert {tuple(r["edges"]) for r in divergent} == set(bubbles)
    new_second = [r for r in records if r["proper"] and r["source_included"] and r["degree_without_derivative"]+2 >= 0]
    assert new_second and all(r["degree_without_derivative"] == -2 for r in new_second)
    return {"left":left,"right":right,"edges":edges,
            "edge_subsets_examined":(1 << len(edges))-1,
            "one_particle_irreducible_subgraphs":records,
            "nonzero_proper_forests":[list(c) for size in range(3) for c in combinations(range(2),size)],
            "additional_second_derivative_candidates":new_second}


def covariance_count(tensor):
    return 0 if tensor == "momentum" else 2 if tensor == "double" else 1


def tilted_power(order, block, tensor):
    if tensor == "np":
        return order+int(block == "bb")
    if tensor == "nr":
        return order+int(block[1] == "b")
    if tensor == "pr":
        return order+int(block[0] == "b")
    if tensor == "double":
        return order
    return order+block.count("b")


@lru_cache(None)
def gaussian_coefficients(order, m, block, tensor):
    # Coefficients of a^(m-j)*B^j in d_t^m of the normalized tilted
    # four-barred-dimensional Gaussian. The common extra a^t is separate.
    power = tilted_power(order,block,tensor)
    return tuple(sp.factorial(m)*sp.binomial(m+power+1, m-j)
                 *sp.Integer(2)**(m-j)/sp.factorial(j)
                 for j in range(m+1))


def gaussian_derivation_checks():
    a,B,t,order = sp.symbols("variance barred_mean_squared tilt order",nonnegative=True)
    checked = 0
    for h in range(5):
        for m in range(3):
            for block,tensor in blocks(h):
                power=tilted_power(h,block,tensor)
                generating=(1-2*a*t)**(-2-power)*sp.exp(B*t/(1-2*a*t))
                original=sp.expand(sp.diff(generating,t,m).subs(t,0))
                expected=sum(c*a**(m-j)*B**j for j,c in enumerate(gaussian_coefficients(h,m,block,tensor)))
                assert sp.expand(original-expected)==0
                checked+=1
    # Direct independent coordinate Gaussian integration with a null barred
    # vector (1,i,0,0); no hatted direction or output tensor is removed.
    variance=sp.Symbol("variance")
    component_checks=0
    for dimensions in (5,7):
        means=sp.symbols(f"mean0:{dimensions}")
        barred_square=sum(q*q for q in means[:4])
        null=[1,sp.I]+[0]*(dimensions-2)
        null_mean=means[0]+sp.I*means[1]

        @lru_cache(None)
        def moment(exponents):
            out=sp.Integer(1)
            for index,degree in enumerate(exponents):
                out*=sum(sp.binomial(degree,2*j)*sp.factorial2(2*j-1)*variance**j*means[index]**(degree-2*j)
                         for j in range(degree//2+1))
            return sp.expand(out)

        for h,m,n,p in product(range(3),range(3),range(dimensions),range(dimensions)):
            original=0
            for paired in product(range(4),repeat=m):
                for ones in range(h+1):
                    powers=[0]*dimensions
                    powers[n]+=1; powers[p]+=1
                    powers[0]+=h-ones; powers[1]+=ones
                    for index in paired:powers[index]+=2
                    original+=sp.binomial(h,ones)*sp.I**ones*moment(tuple(powers))
            block=("b" if n<4 else "h")+("b" if p<4 else "h")
            expected=0
            for b,tensor in blocks(h):
                if b!=block:continue
                if tensor=="np":external=int(n==p)*null_mean**h
                elif tensor=="nr":external=h*null[n]*means[p]*null_mean**(h-1)
                elif tensor=="pr":external=h*null[p]*means[n]*null_mean**(h-1)
                elif tensor=="double":external=h*(h-1)*null[n]*null[p]*null_mean**(h-2)
                else:external=means[n]*means[p]*null_mean**h
                expected+=external*sum(c*variance**(m-j+covariance_count(tensor))*barred_square**j
                                       for j,c in enumerate(gaussian_coefficients(h,m,b,tensor)))
            assert sp.expand(original-expected)==0
            component_checks+=1
    return {"independent_generating_function_checks":checked,
            "direct_coordinate_Gaussian_identities":component_checks,
            "hatted_directions_in_coordinate_checks":[1,3],
            "continued_dimension_not_set_by_checks":True}


def gamma_expansion(nums,dens,depth=3):
    rational,logarithm,euler=sp.Integer(1),sp.Integer(0),sp.Integer(0)
    for sign,factors in ((1,nums),(-1,dens)):
        for integer,slope in factors:
            slope=sp.Integer(slope)
            if integer<=0:
                for j in range(integer,1):rational*=(j+slope*EPSILON)**(-sign)
            else:
                for j in range(1,integer):rational*=(j+slope*EPSILON)**sign
            euler-=sign*slope
            logarithm+=sum(sign*(-1)**k*sp.zeta(k)*slope**k*EPSILON**k/k for k in range(2,depth+1))
    return rational,logarithm,euler


def exp_series(polynomial,depth):
    coefficients=[sp.Integer(1)]
    for degree in range(1,depth+1):
        coefficients.append(sp.expand(sum(k*polynomial.coeff(EPSILON,k)*coefficients[degree-k]
                                          for k in range(1,degree+1))/degree))
    return sum(c*EPSILON**j for j,c in enumerate(coefficients))


@lru_cache(None)
def scalar_forest(order,m,j,count,remaining,remaining_gauge):
    nums=[(0,1),(1,-1),(1,-1)]*remaining
    dens=[(2,-2)]*remaining+[(m+2,remaining),(m+order+3,-remaining-2)]
    nums += [(1+j-count,remaining+1),(m-j+count+1,-1),(order+2+j-count,-remaining-1)]
    rational,logarithm,euler=gamma_expansion(nums,dens)
    assert euler==-remaining-1
    rational*=(-1)**(2-remaining)*(1-EPSILON)**remaining_gauge/EPSILON**(2-remaining)
    series=sp.series(sp.cancel(rational*EPSILON**3),EPSILON,0,4).removeO()
    polynomial=sp.Poly(sp.expand(series*exp_series(logarithm-(remaining+1)*EPSILON*LOG,3)),EPSILON)
    return sp.expand(sum(polynomial.coeff_monomial(EPSILON**j)*EPSILON**(j-3) for j in range(4)))


@lru_cache(None)
def tensor_forest(order,m,block,tensor,remaining,remaining_gauge):
    count=covariance_count(tensor)
    return sp.expand(sum(c*RATIO**j/sp.Integer(2)**(m-j+count)
                         *scalar_forest(order,m,j,count,remaining,remaining_gauge)
                         for j,c in enumerate(gaussian_coefficients(order,m,block,tensor))))


def sewn_numerator(left,right,block):
    mleft,mright=left.count("M"),right.count("M")
    if mleft+mright==0:return (1,)
    if mleft+mright==1:return (-int(block[0 if mleft else 1]=="b"),2)
    if mleft==2:return (0,-(3 if block[0]=="b" else 1),4)
    if mright==2:return (0,-(3 if block[1]=="b" else 1),4)
    return (int(block=="bb"),-2*block.count("b"),4)


@lru_cache(None)
def forest_coefficients(order,left,right,block,tensor,contracted):
    surviving=[s for j,s in enumerate(left+right) if j not in contracted]
    return sp.expand(sum(weight*tensor_forest(order,m,block,tensor,len(surviving),surviving.count("G"))
                         for m,weight in enumerate(sewn_numerator(left,right,block))))


def exact_coefficients(orders=(0,1,2)):
    records,checks={},0
    exchange={"np":"np","nr":"pr","pr":"nr","double":"double","momentum":"momentum"}
    for order in orders:
        order_records={}
        for left,right in placements():
            key=f"{left or 'none'}__{right or 'none'}"
            order_records[key]={}
            for block,tensor in blocks(order):
                forests=[(0,1),(0,),(1,),()]
                terms=[forest_coefficients(order,left,right,block,tensor,c) for c in forests]
                total=sp.expand(sum(terms))
                coefficients={power:sp.factor(total.coeff(EPSILON,power)) for power in range(-3,1)}
                for power in range(-3,0):
                    assert not coefficients[power].has(LOG),(order,key,block,tensor,power,coefficients[power])
                    if tensor=="double":
                        # This tensor includes p^2, so a linear barred/full
                        # ratio multiplies bar(p)^2 and is a local polynomial.
                        assert sp.Poly(coefficients[power],RATIO).degree()<=1
                    else:
                        assert not coefficients[power].has(RATIO),(order,key,block,tensor,power,coefficients[power])
                    if tensor=="momentum":assert coefficients[power]==0
                    checks+=1
                order_records[key][f"{block}_{tensor}"]={
                    "coefficients":{str(p):str(v) for p,v in coefficients.items()},
                    "ordered_forests":[{"contracted_bubble_indices":list(c),"laurent_series":str(v)} for c,v in zip(forests,terms)]}
        for left,right in placements():
            key=f"{left or 'none'}__{right or 'none'}"
            opposite=f"{right or 'none'}__{left or 'none'}"
            for block,tensor in blocks(order):
                first=order_records[key][f"{block}_{tensor}"]["coefficients"]
                second=order_records[opposite][f"{block[::-1]}_{exchange[tensor]}"]["coefficients"]
                assert first==second
                checks+=1
        records[str(order)]=order_records
        print(f"PASS exact derivative order {order}: {12*len(blocks(order))} open tensor blocks",flush=True)
    control=records["1"]["GG__none"]["bb_nr"]["coefficients"]
    assert sp.sympify(control["-3"])!=0
    assert sp.sympify(records["2"]["GG__none"]["bb_double"]["coefficients"]["-3"])!=0
    mixed=records["1"]["GM__none"]["bb_np"]["ordered_forests"]
    assert sp.expand(sp.sympify(mixed[1]["laurent_series"])-sp.sympify(mixed[2]["laurent_series"]))!=0
    return records,checks


def zero_derivative_legacy_checks(records):
    # Hard-coded previously published residues are independent targets for
    # the new arbitrary-word formula; no old integration function is called.
    targets={
        ("GG__none","bb_np"):(sp.Rational(1,12),sp.Rational(1,24),-sp.Rational(1,16)),
        ("MM__none","bb_np"):(sp.Rational(1,12),sp.Rational(5,72),-sp.Rational(11,108)),
        ("MM__none","hh_np"):(sp.Rational(1,9),sp.Rational(5,216),-sp.Rational(367,2592)),
        ("M__M","bb_np"):(sp.Rational(1,12),sp.Rational(1,24),-sp.Rational(7,72)),
        ("M__M","hh_np"):(sp.Rational(1,6),sp.Rational(1,72),-sp.Rational(185,864)),
        ("GM__none","bb_np"):(sp.Rational(1,12),sp.Rational(1,18),-sp.Rational(23,216)),
        ("GM__none","hh_np"):(sp.Rational(1,9),sp.Rational(1,27),-sp.Rational(25,162))}
    for (placement,tensor),expected in targets.items():
        got=records["0"][placement][tensor]["coefficients"]
        assert tuple(sp.sympify(got[str(p)]) for p in (-3,-2,-1))==expected
    metric=sp.sympify(records["0"]["GG__none"]["bb_np"]["coefficients"]["0"])
    assert sp.expand(metric-(-LOG**3/12+3*LOG**2/8-9*LOG/8+sp.Rational(91,96)+sp.zeta(3)/6))==0
    momentum=sp.sympify(records["0"]["GG__none"]["bb_momentum"]["coefficients"]["0"])
    assert sp.expand(momentum-(LOG**2/2-LOG/2+sp.Rational(3,4)))==0
    return {"distinct_previously_calculated_pole_blocks":len(targets),
            "independent_zero_word_full_gauge_finite_blocks":2}


def gamma_trace_check():
    a,d=sp.symbols("a d")
    assert sp.expand((d+2)*(d/2-1)/2+(a-d/2)*(d/2-a+2)-(a-1)*(d-a+1))==0
    return {"rank_three_trace_identity_exact":True,
            "normalized_identity":"(d+2)*(d/2-1)/2+(a-d/2)*(d/2-a+2)=(a-1)*(d-a+1)"}


def original_outer_derivative_factors():
    # Execute only the two self-contained original Wick-sign functions.
    # Importing the complete historical engine is unnecessary for this
    # literal attachment audit, and its integrations are not reused.
    path=HERE.parent/"stage29"/"source_pole.py"
    tree=ast.parse(path.read_text())
    selected=[node for node in tree.body if isinstance(node,ast.FunctionDef)
              and node.name in ("permutation_sign","literal_attachments")]
    assert len(selected)==2
    namespace={"sp":sp,"product":product}
    exec(compile(ast.Module(body=selected,type_ignores=[]),str(path),"exec"),namespace)
    records=namespace["literal_attachments"]()
    assert len(records)==16
    for channel,expected in (("direct",1),("crossed",-1)):
        rows=[r for r in records if r["channel"]==channel]
        assert len(rows)==8
        assert sum(sp.Rational(r["coefficient_before_angular_integral"]) for r in rows)==expected
        for row in rows:
            # The loop momentum is defined by the original first source
            # slot, so its sign is independent of source-to-vertex swaps.
            route={source:(1 if source==0 else -1) for source in row["source_to_vertex"]}
            assert route[0]==1 and route[1]==-1
            row["first_source_derivative_momentum_sign"]=route[0]
            row["second_source_derivative_momentum_sign"]=route[1]
    return {"original_source_file":"stage29/source_pole.py",
            "literal_original_attachments":records,
            "all_word_factor":"i^(r+s)*(-1)^s in source-slot-defined k routing",
            "crossed_external_momentum_rule":"exchange C,c,p with D,d,-p everywhere"}


def certificate():
    census=[graph_census(left,right) for left,right in placements()]
    gaussian=gaussian_derivation_checks()
    print("PASS all original source-containing cycles have scaleless cographs",flush=True)
    records,checks=exact_coefficients()
    return {"schema":"stage31-derivative-three-loop-source-selfenergy-v1",
            "source":"(partial_{+dot_a1}...partial_{+dot_ar} barlambda^A_dot_a)(partial_{+dot_b1}...partial_{+dot_bs} barlambda^B_dot_b)",
            "source_total_momentum":0,
            "momentum_routing":"first source factor k, second source factor -k; Fourier exp(+i*k*x)",
            "derivative_multiplier":"i^(r+s)*(-1)^s; all r+s sigma^R_{+dot_a} factors remain",
            "outputs":"Lambda^C_c(p),Lambda^D_d(-p); both original spinor indices open",
            "p_squared":"positive; full barred and hatted p retained",
            "coupling_and_loop_unit":"g^6/(16*pi^2)^3",
            "graph_census":census,
            "edge_subsets_examined":sum(x["edge_subsets_examined"] for x in census),
            "nonzero_proper_forests":sum(len(x["nonzero_proper_forests"]) for x in census),
            "Gaussian_derivation_checks":gaussian,
            "gamma_trace_check":gamma_trace_check(),
            "original_outer_derivative_factors":original_outer_derivative_factors(),
            "zero_word_legacy_checks":zero_derivative_legacy_checks(records),
            "all_twelve_placements_by_derivative_order":records,
            "pole_locality_and_exchange_checks":checks,
            "negative_controls":{"external_momentum_multiplication_omits_nonzero_nr_tensor":True,
                                 "second_derivative_double_contraction_is_nonzero":True,
                                 "mixed_single_counterterm_forests_unequal":True,
                                 "extra_source_subgraph_counterterms_not_assumed_zero":True},
            "scope":"Complete specified ordinary-derivative source family with two one-loop gauge/matter self-energies, massless scalar tadpole cographs for extra source subtractions, all open tensors and strict proper pole subtraction. Overall regular-basis source subtraction, covariant connection-source vertices, finite restoring insertions, source partners, action-breaking graphs and physical Q3 are not supplied.",
            "all_checks_pass":True}


def coefficient_tables(data):
    out=["# Complete pole and finite coefficients for the derivative source family", "",
         "These are the scalar coefficients of the exact open tensor rows in "
         "[the derivation](q3_derivative_selfenergy.md). Each retains its original "
         "placement colour factor, the two Majorana output indices and the factor "
         "`g^6/(16*pi^2)^3`. The Fourier derivative factor is "
         "`i^(r+s)*(-1)^s`; source total momentum is zero. "
         "Overall regular-basis source subtraction has not been performed.", "",
         "The exact Gamma formula in the derivation covers every derivative order. "
         "The following tables evaluate all 324 allowed blocks through total "
         "derivative order two. Every one of the four original forest terms is "
         "also stored in the accompanying JSON certificate.", ""]
    word=lambda w:"none" if w=="none" else " then ".join("gauge" if c=="G" else "matter" for c in w)
    tensor_names={"np":"metric", "momentum":"momentum product", "nr":"first open index contracted with a derivative",
                  "pr":"second open index contracted with a derivative", "double":"both open indices contracted with derivatives"}
    symbols={LOG:r"\log\frac{p^2}{\mu^2}",RATIO:r"\frac{\bar p^2}{p^2}"}
    for order,placements_data in sorted(data["all_twelve_placements_by_derivative_order"].items(),key=lambda x:int(x[0])):
        out += [f"## Total derivative order {order}", ""]
        for placement,entries in sorted(placements_data.items()):
            left,right=placement.split("__")
            out += [f"### First path: {word(left)}; second path: {word(right)}", "",
                    "| Open indices and tensor | Coefficient of epsilon^-3 | Coefficient of epsilon^-2 | Coefficient of epsilon^-1 | Finite coefficient |",
                    "|---|---|---|---|---|"]
            for key,row in sorted(entries.items()):
                block,tensor=key.split("_",1)
                label=" / ".join("barred" if c=="b" else "hatted" for c in block)+"; "+tensor_names[tensor]
                values=["$"+sp.latex(sp.sympify(row["coefficients"][str(p)]),symbol_names=symbols)+"$" for p in (-3,-2,-1,0)]
                out.append("| "+" | ".join([label]+values)+" |")
            out.append("")
    return "\n".join(out)+"\n"


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    data=certificate()
    encoded=json.dumps(data,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==encoded,"derivative source certificate changed"
    else:path.write_text(encoded)
    tables=HERE/"q3_derivative_coefficients.md"
    table_content=coefficient_tables(data)
    if args.check:assert tables.read_text()==table_content,"derivative coefficient tables changed"
    else:tables.write_text(table_content)
    print(json.dumps({"all_checks_pass":True,"placements":12,
                      "zero_first_second_derivative_open_tensor_blocks":324,
                      "nonzero_proper_forests":data["nonzero_proper_forests"],
                      "edge_subsets":data["edge_subsets_examined"],
                      "Gaussian_checks":data["Gaussian_derivation_checks"],
                      "pole_locality_and_exchange_checks":data["pole_locality_and_exchange_checks"]},sort_keys=True))


if __name__=="__main__":main()
