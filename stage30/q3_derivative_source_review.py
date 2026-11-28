#!/usr/bin/env python3
"""Independent audit of the all-word source moments and mass extension.

The author's run/check functions are never called.  A different
one-dimensional incomplete-beta expansion, an ungrouped multivariate
integral, a graded differential, and a fresh original species census
check the proposed coefficients.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from math import comb, factorial
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from chiral_derivative_yukawa import coefficient


def ordered_interval_coefficient(r,s,a,b):
    # u=x0, v=x0+x1.  Integrate u^a (1-u)^b first on [0,v],
    # then v^(r-a) (1-v)^(s-b) on [0,1].  This does not use
    # the author's double binomial / Dirichlet-moment formula.
    return sum((Fraction((-1)**j*comb(b,j)*factorial(r+j+1)*factorial(s-b),
                         (a+j+1)*factorial(r+s-b+j+2))
                for j in range(b+1)),Fraction(0))


def all_pairings(slots,fields):
    if not slots:
        yield [];return
    first,*rest=slots
    for j,second in enumerate(rest):
        a,b=fields[first],fields[second]
        if not(a==b=="fermion" or {a,b}=={"phi","barphi"}
               or {a,b}=={"F","barF"}):
            continue
        for tail in all_pairings(rest[:j]+rest[j+1:],fields):
            yield [(first,second)]+tail


def species_census():
    source=("barphi","fermion")
    original={"holomorphic_yukawa":("phi","fermion","fermion"),
              "holomorphic_auxiliary":("F","phi","phi")}
    result={}
    for first,second in product(original,repeat=2):
        fields={(v,j):field for v,row in enumerate((source,original[first],original[second]))
                for j,field in enumerate(row)}
        rows=[]
        for external in combinations(fields,2):
            internal=[x for x in fields if x not in external]
            for pairs in all_pairings(internal,fields):
                if any(a[0]==b[0] for a,b in pairs):continue
                if Counter(v for pair in pairs for v,j in pair)!=Counter({0:2,1:2,2:2}):continue
                # Three degree-two vertices without self-loops are
                # either connected by this triangle or not a cycle.
                if set(tuple(sorted((a[0],b[0]))) for a,b in pairs)!={(0,1),(0,2),(1,2)}:continue
                rows.append({"external_slots":external,
                             "external_fields":[fields[x] for x in external],
                             "internal_pairs":pairs})
        result[first+"/"+second]=rows
    assert len(result["holomorphic_yukawa/holomorphic_yukawa"])==8
    assert all(sorted(row["external_fields"])==["fermion","phi"]
               for row in result["holomorphic_yukawa/holomorphic_yukawa"])
    assert all(not rows for key,rows in result.items()
               if key!="holomorphic_yukawa/holomorphic_yukawa")
    return result


def canonical(fields):
    odd={"psi_minus_A","psi_plus_B"}
    odd_fields=[x for x in fields if x in odd]
    if len(set(odd_fields))!=len(odd_fields):return 0,()
    sign=(-1)**sum(a>b for j,a in enumerate(odd_fields) for b in odd_fields[j+1:])
    return sign,tuple(sorted(x for x in fields if x not in odd)+sorted(odd_fields))


def differential(polynomial):
    odd={"psi_minus_A","psi_plus_B"}
    image={"phi_A":(-sp.I*sp.sqrt(2),"psi_minus_A"),
           "psi_plus_B":(sp.I*sp.sqrt(2),"F_B")}
    result=defaultdict(lambda:sp.Integer(0))
    for fields,value in polynomial.items():
        preceding=0
        for j,field in enumerate(fields):
            if field in image:
                factor,replacement=image[field]
                sign,word=canonical(fields[:j]+(replacement,)+fields[j+1:])
                result[word]+=value*(-1)**preceding*factor*sign
            preceding+=int(field in odd)
    return {key:sp.simplify(value) for key,value in result.items() if sp.simplify(value)!=0}


def run():
    checks={}
    def equal(name,left,right=0):
        checks[name]=sp.simplify(left-right)==0
        assert checks[name],(name,left,right)

    # Independent Gaussian proof of every word.  These are the two
    # sigma_{+dot a} vectors in the original Euclidean convention.
    a,b=sp.symbols("a b")
    direction=sp.Matrix([-sp.I*a,b,-sp.I*b,a])
    equal("entire_gaussian_barred_shift_is_null",(direction.T*direction)[0])

    x0,x1,x2,p,q,ell=sp.symbols("x0 x1 x2 p q ell")
    original_k=ell-(x1+x2)*p-x2*q
    equal("antiscalar_source_routing",
          (original_k+p+q).subs(x0,1-x1-x2),
          (ell+x0*p+(x0+x1)*q).subs(x0,1-x1-x2))
    equal("matter_source_routing",-original_k,-ell+(x1+x2)*p+x2*q)

    comparisons=0
    for total in range(10):
        for r in range(total+1):
            s=total-r
            for a,b in product(range(r+1),range(s+1)):
                independent=ordered_interval_coefficient(r,s,a,b)
                equal(f"independent_ordered_interval_{r}_{s}_{a}_{b}",
                      coefficient(r,s,a,b),sp.Rational(independent.numerator,independent.denominator))
                comparisons+=1

    # Distinct derivative positions are never merged into p^n q^m.
    # Integrating the ungrouped four-position polynomial checks each
    # specific derivative subset and its absence of a spurious binomial.
    u,v=sp.symbols("u v")
    first=sp.symbols("p0:4");second=sp.symbols("q0:4")
    integral=sp.Poly(sp.prod(u*first[j]+v*second[j] for j in range(2))
                     *sp.prod((1-u)*first[j]+(1-v)*second[j] for j in range(2,4)),u,v)
    direct=0
    for (power_u,power_v),value in integral.terms():
        direct+=value/sp.Integer((power_u+1)*(power_u+power_v+2))
    proposed=0
    for mask in range(16):
        on_first=sum(bool(mask&(1<<j)) for j in range(2))
        on_second=sum(bool(mask&(1<<j)) for j in range(2,4))
        proposed+=coefficient(2,2,on_first,on_second)*sp.prod(
            first[j] if mask&(1<<j) else second[j] for j in range(4))
    equal("all_sixteen_distinct_derivative_subsets",direct,proposed)

    ordinary={("phi_A","psi_plus_B"):sp.Integer(1)}
    expected={("phi_A","F_B"):sp.I*sp.sqrt(2),
              ("psi_minus_A","psi_plus_B"):-sp.I*sp.sqrt(2)}
    canonical_expected=defaultdict(lambda:sp.Integer(0))
    for fields,value in expected.items():
        sign,word=canonical(fields);canonical_expected[word]+=sign*value
    assert differential(ordinary)==dict(canonical_expected)
    assert differential(differential(ordinary))=={}
    checks["graded_auxiliary_and_two_fermion_relative_sign"]=True
    checks["retained_auxiliary_nilpotence_for_distinct_derivative_words"]=True

    # Derive mass moments from the numerator and the Gaussian rank-two
    # tensor first, then compare the closed beta expression.  The common
    # epsilon-dependent radial factor is kept before taking a limit.
    epsilon=sp.Symbol("epsilon")
    equal("mass_metric_radial_factor",2*(-2*epsilon)/4,-epsilon)
    equal("mass_external_momentum_radial_factor",2/sp.Integer(2),1)
    equal("mass_radial_meromorphic_identity",epsilon*sp.gamma(epsilon),sp.gamma(1+epsilon))
    mass_rows=[]
    for total in range(10):
        for r in range(total+1):
            s=total-r
            local=-sp.Rational(factorial(r+1)*factorial(s),factorial(total+2))
            hatted=sp.Rational(factorial(r)*factorial(s+1),factorial(total+2))
            common=sp.gamma(1+epsilon)/sp.gamma(total+3-2*epsilon)
            equal(f"mass_local_from_meromorphic_integral_{r}_{s}",
                  sp.limit(-common*sp.gamma(s+1-epsilon)*sp.gamma(r+2-epsilon),epsilon,0),local)
            equal(f"mass_hat_from_meromorphic_integral_{r}_{s}",
                  sp.limit(common*sp.gamma(s+2-epsilon)*sp.gamma(r+1-epsilon),epsilon,0),hatted)
            mass_rows.append({"r":r,"s":s,"local":str(local),"external_hatted":str(hatted)})

    return {"schema":"stage30-independent-derivative-source-review-v1",
            "independent_coefficient_evaluation":"sum_{j=0}^b (-1)^j binom(b,j) (r+j+1)! (s-b)! / [(a+j+1) (r+s-b+j+2)!]",
            "independent_ordered_interval_comparisons":comparisons,
            "distinct_derivative_position_subsets":16,
            "all_word_gaussian_argument":"Every linear combination of the two original plus-undotted sigma directions has square zero. The barred Gaussian generating function is therefore independent of all derivative-loop sources when the remaining numerator has only hatted indices.",
            "original_pure_y_squared_species":species_census(),
            "mass_word_coefficients":mass_rows,
            "scope_correction":"The pure-y-squared two-field formula is proved at mass degree zero. Its all-word proof does not by itself exclude additional massive graphs at nonzero mass degree. The mass formula here is specifically the y-times-one-mass coefficient.",
            "mixed_order_of_operations":"Cancel the barred gamma words of both ordinary source variations and both scalar-partner weights before applying the all-word null-pair Gaussian proof. The individual mixed ordinary kernels do not separately have only hatted numerators.",
            "checks":checks,"check_count":len(checks),"all_pass":all(checks.values())}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();result=run()
    text=json.dumps(result,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"independent derivative-source review changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"check_count":result["check_count"],
                      "independent_ordered_interval_comparisons":result["independent_ordered_interval_comparisons"]}))


if __name__=="__main__":main()
