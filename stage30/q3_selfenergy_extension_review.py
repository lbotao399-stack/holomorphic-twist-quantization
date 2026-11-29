#!/usr/bin/env python3
"""Independent formula audit of root's matter/mixed three-loop families.

Uses a new two-generator Clifford multiplication, direct Gaussian Wick
moments, and an independent normalized-Gamma power-series engine.  No
author calculation module is imported.  All finite tensors and poles
are compared with the reported certificates.
"""
from __future__ import annotations

import argparse
from functools import cache
import hashlib
from itertools import product
import json
from pathlib import Path

import sympy as sp

HERE=Path(__file__).resolve().parent
e=sp.Symbol("epsilon")
L=sp.Symbol("log_p2_over_mu2")
P=sp.Symbol("bar_p_squared_over_p_squared")


def multiply_series(first,second):
    return [sp.expand(sum(first[j]*second[k-j] for j in range(k+1))) for k in range(4)]


@cache
def gamma_moment(r,m,l,metric):
    if metric:
        numerator=[(l,r+1),(m-l+2,-1),(l+1,-r-1)]
        inverse_power=m+1-l
    else:
        numerator=[(l+1,r+1),(m-l+1,-1),(l+2,-r-1)]
        inverse_power=m-l
    denominator=[(m+2,r),(m+3,-r-2)]
    numerator += [(0,1)]*r+[(1,-1)]*(2*r)
    denominator += [(2,-2)]*r
    power=-(2-r)
    rational=[sp.Integer(1),0,0,0]
    gamma_slopes=[]
    for direction,arguments in ((1,numerator),(-1,denominator)):
        for integer,slope in arguments:
            gamma_slopes.append((direction,slope))
            if integer==0:
                assert slope!=0
                power-=direction
                rational=[x*(sp.Rational(1,slope) if direction==1 else slope) for x in rational]
            else:
                for j in range(1,integer):
                    factor=([sp.Integer(j),sp.Integer(slope),0,0] if direction==1
                            else [sp.Rational(1,j)*(-sp.Rational(slope,j))**k for k in range(4)])
                    rational=multiply_series(rational,factor)
    # The original exp[(r+1) gamma_E epsilon] cancels the full
    # logarithmic Gamma(1+slope*epsilon) linear Euler coefficient.
    assert sum(direction*slope for direction,slope in gamma_slopes)==r+1
    a1=-(r+1)*L
    a2=sp.zeta(2)*sum(direction*slope**2 for direction,slope in gamma_slopes)/2
    a3=-sp.zeta(3)*sum(direction*slope**3 for direction,slope in gamma_slopes)/3
    exponential=[1,a1,a2+a1*a1/2,a3+a1*a2+a1**3/6]
    regular=multiply_series(rational,exponential)
    return {power+k:sp.expand(value/sp.Integer(2)**inverse_power)
            for k,value in enumerate(regular) if power+k<=0}


def gaussian_tables():
    ell=sp.symbols("ell0:6")
    shift=sp.symbols("shift0:6")
    variance=sp.Symbol("variance")
    shifted=[ell[j]+shift[j] for j in range(6)]
    barred_square=sum(x*x for x in shifted[:4])
    shifted_barred_square=sum(x*x for x in shift[:4])
    metric={True:((1,),(6,1),(48,16,1)),False:((1,),(4,1),(24,12,1))}
    momentum={2:((1,),(8,1),(80,20,1)),1:((1,),(6,1),(48,16,1)),0:((1,),(4,1),(24,12,1))}
    def expectation(expression):
        answer=sp.Integer(0)
        for powers,coefficient in sp.Poly(expression,*ell).terms():
            if any(power%2 for power in powers):continue
            answer+=coefficient*sp.prod(sp.factorial2(power-1)*variance**(power//2)
                                        for power in powers if power)
        return sp.expand(answer)
    records=[]
    for m in range(3):
        for first,second in ((0,0),(4,4),(0,1),(0,4),(4,5)):
            actual=expectation(shifted[first]*shifted[second]*barred_square**m)
            expected=sp.Integer(0)
            if first==second:
                expected+=sum(coefficient*variance**(m+1-l)*shifted_barred_square**l
                              for l,coefficient in enumerate(metric[first<4][m]))
            bar_count=int(first<4)+int(second<4)
            expected+=shift[first]*shift[second]*sum(
                coefficient*variance**(m-l)*shifted_barred_square**l
                for l,coefficient in enumerate(momentum[bar_count][m]))
            assert sp.expand(actual-expected)==0
            records.append({"barred_square_power":m,"open_indices":[first,second],"all_shift_components_retained":True})
    return metric,momentum,records


def sewing():
    B,H=sp.symbols("bar_k_squared hat_k_squared")
    squares=(-B,-H)
    def clifford(first,second):
        result={}
        for wa,ca in first.items():
            for wb,cb in second.items():
                word=list(wa)+list(wb);value=ca*cb
                while any(word[j]>word[j+1] for j in range(len(word)-1)):
                    for j in range(len(word)-1):
                        if word[j]>word[j+1]:word[j],word[j+1]=word[j+1],word[j];value=-value
                for index in (0,1):
                    count=word.count(index)
                    value*=squares[index]**(count//2)
                    word=[x for x in word if x!=index]+([index] if count%2 else [])
                key=tuple(sorted(word));result[key]=sp.expand(result.get(key,0)+value)
        return {key:value for key,value in result.items() if value!=0}
    full={(0,):1,(1,):1};bar={(0,):1}
    one=clifford(clifford(full,bar),full)
    two=clifford(clifford(one,bar),full)
    assert one=={(0,):H-B,(1,):-2*B}
    assert two=={(0,):B*B-3*B*H,(1,):3*B*B-B*H}
    gauge=clifford(clifford(full,full),full)
    assert gauge=={(0,):-B-H,(1,):-B-H}
    return {"one_matter_original_Clifford_numerator":{str(k):str(v) for k,v in one.items()},
            "two_matter_original_Clifford_numerator":{str(k):str(v) for k,v in two.items()},
            "gauge_sewing_original_Clifford_numerator":{str(k):str(v) for k,v in gauge.items()},
            "propagator_phases":"(-i)^3=i for one insertion, (-i)^5=-i for two; these give the reported original sewn propagator polynomials without changing a numerator to its full-slash substitute"}


def tensor_coefficients(placement,types,metric,mixed,tables):
    metric_table,momentum_table=tables
    first,second=types
    if mixed:
        weights=(-1,2) if first=="b" else (0,2)
    elif placement=="11":
        count=types.count("b")
        weights=(1,-4,4) if count==2 else ((0,-2,4) if count==1 else (0,0,4))
    else:
        selected=first if placement=="20" else second
        weights=(0,-3,4) if selected=="b" else (0,-1,4)
    result={power:sp.Integer(0) for power in (-3,-2,-1,0)}
    for r,m in product(range(3),range(len(weights))):
        if weights[m]==0:continue
        angular=(metric_table[first=="b"][m] if metric else momentum_table[types.count("b")][m])
        if mixed:
            forest=({0:1} if r==0 else ({0:-2,1:1} if r==1 else {0:1,1:-1}))
        else:
            forest={0:sp.binomial(2,r)*(-1)**(2-r)}
        for l,angular_coefficient in enumerate(angular):
            scalar=gamma_moment(r,m,l,metric)
            for power,value in scalar.items():
                for shift,factor in forest.items():
                    if power+shift in result:
                        result[power+shift]+=weights[m]*angular_coefficient*P**l*factor*value
    return {power:sp.expand(value) for power,value in result.items()}


def run():
    metric,momentum,gaussian=gaussian_tables()
    matter_path=HERE/"q3_matter_source_selfenergy.json"
    mixed_path=HERE/"q3_mixed_source_selfenergy.json"
    matter=json.loads(matter_path.read_text())["full_forest_integrals"]
    mixed=json.loads(mixed_path.read_text())["all_finite_and_pole_coefficients"]
    records=[]
    for name,entry in matter.items():
        placement,types,kind=name.split("_")
        actual=tensor_coefficients(placement,types,kind=="metric",False,(metric,momentum))
        for power in (-3,-2,-1,0):
            expected=sp.sympify(entry["laurent_coefficients"][str(power)],locals={str(e):e,str(L):L,str(P):P})
            assert sp.expand(actual[power]-expected)==0,(name,power,actual[power],expected)
        records.append({"packet":"two_matter","tensor":name,
                        "independent_laurent_coefficients":{str(power):str(value) for power,value in actual.items()}})
    for name,entry in mixed.items():
        types,kind=name.split("_")
        actual=tensor_coefficients("20",types,kind=="metric",True,(metric,momentum))
        for power in (-3,-2,-1,0):
            expected=sp.sympify(entry["laurent_coefficients"][str(power)],locals={str(e):e,str(L):L,str(P):P})
            assert sp.expand(actual[power]-expected)==0,(name,power,actual[power],expected)
        records.append({"packet":"one_gauge_one_matter","tensor":name,
                        "independent_laurent_coefficients":{str(power):str(value) for power,value in actual.items()}})
    assert len(records)==24
    return {"schema":"stage30-independent-matter-mixed-three-loop-formula-review-v1",
            "reviewed_certificate_hashes":{path.name:hashlib.sha256(path.read_bytes()).hexdigest() for path in (matter_path,mixed_path)},
            "independent_original_sewing":sewing(),"independent_direct_Gaussian_Wick_checks":gaussian,
            "independent_normalized_Gamma_comparisons":records,
            "finite_tensor_blocks_checked":24,"Laurent_coefficients_checked":96,
            "formula_review":"Both original metric and momentum Gamma factors follow directly from the Schwinger variance powers and the original Feynman-parameter shift. Every pole and full finite coefficient in all eighteen matter blocks and six mixed blocks agrees with the independent normalized-Gamma calculation. The unequal two single-counterterm mixed forests are retained separately before grouping.",
            "scope":"Formula review of original Clifford sewing, Gaussian moments and complete Laurent evaluation for the stated zero-total-source-momentum families. It does not independently re-enumerate every edge subset or original outer Wick graph, add finite restoring insertions, or identify the complete Q3.",
            "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"independent three-loop extension review changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"Gaussian_Wick_checks":15,"finite_tensor_blocks":24,"Laurent_coefficients":96}))


if __name__=="__main__":main()
