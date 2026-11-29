#!/usr/bin/env python3
"""Independent full-output one-loop gate for the ff*barlambda channel.

The original three-factor graphs are compared to independently frozen
one-loop pair densities.  All ordered fermion outputs, colours, momentum
degrees and zero entries are retained.
"""
from __future__ import annotations
import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import time
import numpy as np
import sympy as sp
import two_loop_exact_engine as E
import two_loop_mixed_run as MIXED
import two_loop_primitive as P
import derivative_q1 as FROZEN

HERE=Path(__file__).resolve().parent
POINT=((1,2,-1,3),(2,-1,3,2),(-1,3,2,1))
EXTERNALS=[("L",0,"C"),("L",1,"D"),("V",2,"F")]
DEGREES=tuple(x for x in itertools.product(range(3),repeat=3) if sum(x)==2)


@lru_cache(None)
def renamed_colour(colour,items,delta):
    mapping=dict(items)
    def name(value):
        return "_"+value if value.startswith("x") and value[1:].isdigit() else mapping.get(value,value)
    factors=[tuple(name(x) for x in row) for row in colour[0]]
    factors += [("d",)+tuple(name(x) for x in row) for row in colour[1]]
    factors.append(("d",*delta))
    term=E.EXACT.EX.term([],1,colour=factors)
    return E.B.Ring(None,None).colour([term],[],{},[])


def terms_at_point(expression,legs):
    variables=sp.symbols("p0:8")
    for monomial,coefficient in sp.Poly(expression,*variables).terms():
        degrees=[0,0,0]
        value=coefficient
        for leg,target in enumerate(legs):
            degrees[target]+=sum(monomial[4*leg:4*leg+4])
            value*=sp.prod(sp.Integer(POINT[target][mu])**monomial[4*leg+mu]
                           for mu in range(4))
        yield tuple(degrees),sp.expand(value)


def expected(dotted,family):
    output={}
    def add(colour,degree,index,value):
        key=colour,degree,index
        output[key]=sp.expand(output.get(key,0)+value)
    ff=FROZEN.evaluate_words(FROZEN.load_raw("f_f_LV_g2"),part=family)
    # Full ff density, followed by the original odd barred-gaugino factor.
    # The reversed ordered external assignment has the explicit Wick minus.
    for (colour,(spinor,vector)),expression in ff.items():
        for active,passive,sign in ((0,1,1),(1,0,-1)):
            active_colour=("C","D")[active]
            passive_colour=("C","D")[passive]
            renamed=renamed_colour(colour,tuple(sorted({"C":active_colour,"D":"F"}.items())),
                                   ("E",passive_colour))
            if renamed is None:
                continue
            colour_sign,target=renamed
            for degree,value in terms_at_point(expression,(active,2)):
                indices=[None,None,vector]
                indices[active]=spinor
                indices[passive]=2+dotted
                add(target,degree,tuple(indices),sign*colour_sign*value)
    mixed=FROZEN.evaluate_words(FROZEN.load_raw(f"f_lb{dotted}_LL_g2"),part=family)
    H=P.TRANSFORM_SYMPY*sp.Matrix(POINT[2])
    # The ff term already contains both unary Q1(f) terms. Only the genuine
    # f*barlambda triangles are added here. A fixed input-bar-lambda delta
    # is precisely the untouched one-site spectator in the frozen data.
    for (colour,(first,second)),expression in mixed.items():
        if colour[1]:
            continue
        for source_f,spectator in (("A","B"),("B","A")):
            mapping={"A":source_f,"B":"E"}
            renamed=renamed_colour(colour,tuple(sorted(mapping.items())),(spectator,"F"))
            if renamed is None:
                continue
            colour_sign,target=renamed
            for degree,value in terms_at_point(expression,(0,1)):
                degree=(degree[0],degree[1],degree[2]+1)
                for vector in range(4):
                    add(target,degree,(first,second,vector),
                        colour_sign*value*H[vector])
    return {key:value for key,value in output.items() if value != 0}


class AuditedOneLoop(E.ExactTwoLoop):
    """Certify the limited word lengths before the scalar terminal routine."""
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.word_census=Counter()

    def hat_struct(self,*args,**kwargs):
        result=super().hat_struct(*args,**kwargs)
        if result is None:
            return result
        lengths=tuple(sorted(map(len,result["words"])))
        momenta=len(result["K"])
        self.word_census[(lengths,momenta)]+=1
        # Odd hatted momentum rank has zero full Gaussian integral.
        # A literal rank-one physical bilinear is zero pointwise.
        # In every remaining branch each word has rank at most two:
        # its antisymmetric remainder has zero identical-constant-spinor
        # bilinear by transposition. No two-loop extension is inferred.
        assert momenta%2 or 1 in lengths or max(lengths,default=0)<=2,(lengths,momenta)
        return result


def encode(output):
    rows=[]
    for group,colours in sorted(output.items()):
        for colour,degrees in sorted(colours.items(),key=lambda x:repr(x[0])):
            for degree,series in sorted(degrees.items()):
                coefficients=[]
                for (power,monomial),tensor in sorted(series.items()):
                    coefficients.append({"epsilon_order":power,"scalar_monomial":monomial,
                                         "shape":[4,4,4],
                                         "tensor":[[[str(E.QQ_I.to_sympy(tensor[a,b,mu]))
                                                     for mu in range(4)]
                                                    for b in range(4)] for a in range(4)]})
                rows.append({"group":group,"colour":colour,"external_degrees":degree,
                             "coefficients":coefficients})
    return rows


def certificate():
    checks,records={},[]
    def check(name,condition):
        checks[name]=bool(condition)
        assert condition,name
    for dotted in (0,1):
        data=MIXED.original_data(dotted)
        tasks,raw,jobs=MIXED.canonical_graphs(data,loops=1,coupling=2,externals=EXTERNALS)
        calculator=AuditedOneLoop(POINT,external_degree=2,maximum_order=2)
        actual={"E":{},"Delta0":{}}
        start=time.monotonic()
        for number,(key,multiplicity) in enumerate(tasks,1):
            result=MIXED.evaluate_key(calculator,data,key,multiplicity,EXTERNALS)
            E.merge(actual[key[0]],result)
            if number%50==0 or number==len(tasks):
                print(f"dot {dotted}: {number}/{len(tasks)} one-loop representatives; "
                      f"{time.monotonic()-start:.1f}s",flush=True)
        targets={}
        for family in ("E","Delta0"):
            target=expected(dotted,family)
            targets[family]=target
            colours=set(actual[family].get("L1",{}))|{key[0] for key in target}
            check(f"only_one_loop_group_{dotted}_{family}",set(actual[family])<={"L1"})
            for ci,colour in enumerate(sorted(colours,key=repr)):
                degrees=actual[family].get("L1",{}).get(colour,{})
                check(f"only_degree_two_{dotted}_{family}_{ci}",
                      all(sum(degree)==2 for degree in degrees))
                for degree in DEGREES:
                    series=degrees.get(degree,{})
                    for scalar in set(series)|{(0,(0,0))}:
                        tensor=series.get(scalar)
                        for index in itertools.product(range(4),repeat=3):
                            got=E.QQ_I.to_sympy(tensor[index]) if tensor is not None else 0
                            wanted=(target.get((colour,degree,index),0)
                                    if scalar==(0,(0,0)) else 0)
                            check(f"full_{dotted}_{family}_{ci}_{degree}_{scalar}_{index}",
                                  sp.expand(got-wanted)==0)
            check(f"nonzero_expected_{dotted}_{family}",
                  bool(target) if family=="E" else True)
        records.append({"source_dotted_index":dotted,
                        "original_contraction_counts":raw,
                        "ordinary_canonical_representatives":len(tasks),
                        "all_original_outputs":{family:encode(result) for family,result in actual.items()},
                        "one_loop_word_census":[{"word_lengths":lengths,"hat_momenta":momenta,"branches":count}
                            for (lengths,momenta),count in sorted(calculator.word_census.items())],
                        "expected_nonzero_entries":{family:len(target) for family,target in targets.items()},
                        "statistics":dict(sorted(calculator.statistics.items()))})
    return {"scope":"Independent original ff*barlambda one-loop g^2 regression against frozen pair densities; not a two-loop result",
            "external_momenta":POINT,"external_axes":["Lambda^C","Lambda^D","V^F"],
            "all_original_output_entries":64,"input_dotted_indices":[0,1],
            "ordered_fermion_signs":"The second assignment of the spectator barred gaugino has a minus sign",
            "source_first_Delta0_sign":-1,
            "pair_formula":"full Q1(ff)*barlambda + fA*genuine_two_site_Q1(fB,barlambda) + fB*genuine_two_site_Q1(fA,barlambda)",
            "hat_word_gate":"Every branch has odd hat-momentum rank, a literal rank-one constant-spinor bilinear, or only rank-zero/two words. This gate is specific to the one-loop comparison.",
            "two_loop_limitation":"The scalar-per-chain backend is not certified for mixed two-loop cross-chain antisymmetric hat words",
            "engine_sha256":hashlib.sha256(Path(E.__file__).read_bytes()).hexdigest(),
            "records":records,"check_count":len(checks),"all_checks_pass":all(checks.values()),"checks":checks}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    options=parser.parse_args()
    result=certificate()
    text=json.dumps(result,indent=2)+"\n"
    path=HERE/"two_loop_mixed_one_loop.json"
    if options.check:
        assert path.read_text()==text
    else:
        path.write_text(text)
    print(json.dumps({"check_count":result["check_count"],"all_checks_pass":result["all_checks_pass"]}))


if __name__=="__main__":
    main()
