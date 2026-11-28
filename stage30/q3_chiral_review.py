#!/usr/bin/env python3
"""Independent algebraic review of original one-loop superpotential restoration.

The spinor calculation uses a formal Clifford word algebra, not the
author's matrix representation.  Original flavour words never commute.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path

import sympy as sp

HERE=Path(__file__).resolve().parent
BAR,HAT,EPSILON=sp.symbols("bar_squared hat_squared epsilon")
ONE={(0,0,0):sp.Integer(1)}
B={(1,0,0):sp.Integer(1)}
H={(0,1,0):sp.Integer(1)}
FIVE={(0,0,1):sp.Integer(1)}


def add(*terms):
    answer=defaultdict(lambda:sp.Integer(0))
    for item in terms:
        for key,value in item.items():
            answer[key]+=value
    return {key:sp.expand(value) for key,value in answer.items() if sp.expand(value)!=0}


def scale(term,value):
    return {key:sp.expand(value*coefficient) for key,coefficient in term.items()
            if sp.expand(value*coefficient)!=0}


def multiply(left,right):
    answer=defaultdict(lambda:sp.Integer(0))
    for (b,h,g),x in left.items():
        for (bb,hh,gg),y in right.items():
            sign=(-1)**(g*bb+h*bb)
            value=x*y*sign*(-BAR)**((b+bb)//2)*(-HAT)**((h+hh)//2)
            answer[((b+bb)%2,(h+hh)%2,(g+gg)%2)]+=value
    return {key:sp.expand(value) for key,value in answer.items() if sp.expand(value)!=0}


def power(word,count):
    value=ONE
    for _ in range(count):
        value=multiply(value,word)
    return value


def trace(word):
    return sp.expand(4*word.get((0,0,0),0))


BLOCKS={"H":scale(add(ONE,FIVE),sp.Rational(1,2)),
        "A":scale(add(FIVE,scale(ONE,-1)),sp.Rational(1,2))}


def formal_word(word):
    value=ONE
    for letter in word:
        value=multiply(value,multiply(add(B,H),BLOCKS[letter]))
    return trace(value)


def angular_average(polynomial):
    denominator=(2-EPSILON)*(3-EPSILON)
    # Beta-distribution moments of the four barred and d-4 hatted
    # directions, derived before assigning epsilon a value.
    factors={(2,0):6/denominator,
             (1,1):-2*EPSILON/denominator,
             (0,2):(-EPSILON)*(1-EPSILON)/denominator}
    result=0
    for (bar,hat),coefficient in sp.Poly(polynomial,BAR,HAT).terms():
        result+=coefficient*factors[(bar,hat)]
    return sp.factor(result)


def cyclic(word):
    return min(word[index:]+word[:index] for index in range(len(word)))


def full_auxiliary_paths(length):
    # Entries of the original inverse free Hessian times its interaction.
    # Every step records the original auxiliary or scalar propagator.
    edges={0:(3,"A",-1), 3:(0,"H",1),
           1:(2,"H",-1), 2:(1,"A",1)}
    output=[]
    for start in range(4):
        at=start;word="";coefficient=1;scalar_propagators=0
        for _ in range(length):
            following,letter,sign=edges[at]
            scalar_propagators+=int(sign==-1)
            coefficient*=sign
            word+=letter
            at=following
        assert at==start
        output.append({"start_block":start,"original_flavour_word":word,
                       "coefficient":coefficient,
                       "scalar_propagators":scalar_propagators})
    return output


def resummed_determinant():
    m,mb=sp.symbols("m bar_m")
    original=add(scale(add(B,H),sp.I),scale(BLOCKS["H"],m),scale(BLOCKS["A"],mb))
    traces={j:trace(power(original,j)) for j in range(1,5)}
    elementary=[sp.Integer(1)]
    for degree in range(1,5):
        elementary.append(sp.expand(sum((-1)**(j-1)*elementary[degree-j]*traces[j]
                                        for j in range(1,degree+1))/degree))
    determinant=sp.factor(elementary[4])
    expected=(BAR+HAT+m*mb)**2-HAT*(m+mb)**2
    assert sp.expand(determinant-expected)==0
    return determinant


def run():
    checks={}
    def equal(name,left,right=0):
        checks[name]=sp.simplify(left-right)==0
        assert checks[name],(name,left,right)

    equal("negative_barred_square",trace(power(B,2)),-4*BAR)
    equal("negative_hatted_square",trace(power(H,2)),-4*HAT)
    assert add(multiply(B,H),multiply(H,B))=={}
    assert add(multiply(FIVE,B),multiply(B,FIVE))=={}
    assert add(multiply(FIVE,H),scale(multiply(H,FIVE),-1))=={}
    checks["complete_formal_split_clifford_relations"]=True

    target=json.loads((HERE/"chiral_quartic.json").read_text())
    target_words={record["word"]:record for record in target["ordered_yukawa_words"]}
    rows=[];finite_by_cycle=defaultdict(lambda:sp.Integer(0))
    pole_by_cycle=defaultdict(lambda:sp.Integer(0))
    for letters in product("HA",repeat=4):
        word="".join(letters)
        numerator=formal_word(word)
        desired=2*HAT**2 if word in ("HHHH","AAAA") else (
            2*BAR**2 if word in ("HAHA","AHAH") else -2*BAR*HAT)
        equal("full_formal_spinor_word_"+word,numerator,desired)
        average=angular_average(numerator)
        pole=-average.subs(EPSILON,0)/8
        finite=-sp.diff(average,EPSILON).subs(EPSILON,0)/8
        equal("independent_finite_word_"+word,finite,
              sp.sympify(target_words[word]["evanescent_finite"]))
        equal("independent_pole_word_"+word,pole,
              sp.sympify(target_words[word]["pole"]))
        finite_by_cycle[cyclic(word)]+=finite
        pole_by_cycle[cyclic(word)]+=pole
        rows.append({"word":word,"formal_numerator":str(numerator),
                     "pole":str(pole),"finite":str(finite)})

    paths=full_auxiliary_paths(4)
    assert all(row["scalar_propagators"]==2 for row in paths)
    assert len({cyclic(row["original_flavour_word"]) for row in paths})==1
    boson_factor=sum(sp.Rational(row["coefficient"],8) for row in paths)
    equal("full_offshell_auxiliary_hessian_cycle",boson_factor,sp.Rational(1,2))
    pole_by_cycle[cyclic("HAHA")]+=boson_factor
    for word,value in pole_by_cycle.items():
        equal("complete_pole_cancelled_"+word,value)

    # All possible local Yukawa numerators with opposite external
    # chiralities.  Scalar propagation forces the two end vertices to
    # have opposite chirality; the middle vertex can have either.
    yukawa=[]
    for left,right in (("H","A"),("A","H")):
        for middle in "HA":
            for label,gamma in (("bar",B),("hat",H)):
                value=BLOCKS[left]
                for item in (gamma,BLOCKS[middle],gamma,BLOCKS[right]):
                    value=multiply(value,item)
                assert value=={},(left,middle,right,label,value)
                checks[f"open_local_yukawa_{left}{middle}{right}_{label}"]=True
                yukawa.append({"end_chiralities":[left,right],"middle":middle,
                               "summed_sector":label,"complete_open_word":0})

    determinant=resummed_determinant()
    checks["independent_Newton_identity_resummed_determinant"]=True
    m,mb=sp.symbols("m bar_m")
    finite=-m*mb*(m+mb)**2/2+(m+mb)**4/24
    from_words=sum(coefficient*m**word.count("H")*mb**word.count("A")
                   for word,coefficient in finite_by_cycle.items())
    equal("independent_resummation_all_finite_words",finite,from_words)
    # The massive radial formula is derived by cancelling the full
    # Gaussian tensor Pochhammer (d/2)_r before the epsilon limit.
    for r,expected in ((1,1),(2,-sp.Rational(1,6)),(3,0),(4,0)):
        value=sp.limit(sp.rf(-EPSILON,r)*sp.gamma(r-2+EPSILON)/sp.gamma(2*r),EPSILON,0)
        equal(f"independent_radial_moment_{r}",value,expected)

    return {"schema":"stage30-independent-pure-superpotential-review-v1",
            "reviewer":"q3_original_dr agent, separate from the calculation author",
            "ordered_formal_clifford_words":rows,
            "full_original_auxiliary_closed_paths":paths,
            "complete_local_yukawa_open_words":yukawa,
            "normalized_original_determinant":str(determinant),
            "finite_resummed_one_flavour":str(sp.expand(finite)),
            "checks":checks,"check_count":len(checks),"all_pass":all(checks.values()),
            "scope":"Independent review of physical local one-loop pure-superpotential bulk restoration with original linear off-shell transformations and specified homogeneous normalization. Not full gauge, composite source or physical Q1-Q3."}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    result=run();text=json.dumps(result,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text()==text,"independent chiral review certificate changed"
    else:
        path.write_text(text)
    print(json.dumps({"all_pass":True,"check_count":result["check_count"],
                      "full_formal_words":16,"open_yukawa_words":8}))


if __name__=="__main__":
    main()
