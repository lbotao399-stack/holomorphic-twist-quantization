#!/usr/bin/env python3
"""Independent exact scalar forest evaluation for chiral fermion-edge graphs.

The original graph numerator and coefficient are supplied separately by
the full Majorana graph calculation. This module imports neither chiral
two-loop author module. It independently integrates both hatted moments.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import q3_source_selfenergy as SERIES


def certificate():
    e,L=SERIES.EPSILON,SERIES.LOG
    h=sp.Symbol("hat_p_squared_over_p_squared")
    # Exact Gaussian contractions before assigning the formal dimension.
    n,a,u=sp.symbols("hatted_dimension gaussian_variance hatted_mean_squared")
    rank_two=n*a+u
    rank_four=(n*n+2*n)*a*a+(2*n+4)*a*u+u*u
    assert sp.expand(rank_four-(n*(n+2)*a*a+2*(n+2)*a*u+u*u))==0
    gaussian={1:[-2*e,sp.Integer(1)],2:[-4*e*(1-e),4*(1-e),sp.Integer(1)]}
    assert sp.expand(rank_two.subs(n,-2*e)-sum(c*a**(1-l)*u**l for l,c in enumerate(gaussian[1])))==0
    assert sp.expand(rank_four.subs(n,-2*e)-sum(c*a**(2-l)*u**l for l,c in enumerate(gaussian[2])))==0
    terms={};moments={}
    for remaining in (0,1):
        pieces=[]
        for rank in (1,2):
            result=0
            for mean_power,coefficient in enumerate(gaussian[rank]):
                numerators=[(0,1),(1,-1),(1,-1)]*remaining+[
                    (mean_power,remaining+1),(rank+1-mean_power,-1),(mean_power+1,-remaining-1)]
                denominators=[(2,-2)]*remaining+[(rank+1,remaining),(rank+2,-remaining-2)]
                rational,logarithm,euler=SERIES.gamma_ratio_data(numerators,denominators,2)
                assert euler==-remaining-1
                rational*=coefficient*h**mean_power/sp.Integer(2)**(rank-mean_power)
                rational*=sp.Rational(-1,2) if remaining else 1/(2*e)
                regular=sp.series(sp.cancel(rational*e*e),e,0,3).removeO()
                polynomial=sp.Poly(sp.expand(regular*SERIES.truncated_exponential(logarithm-(remaining+1)*e*L,2)),e)
                result+=sum(polynomial.coeff_monomial(e**j)*e**(j-2) for j in range(3))
            pieces.append(sp.expand(result))
            moments[f"remaining{remaining}_hat_degree{2*rank}"]=str(sp.expand(result))
        terms[remaining]=sp.expand(pieces[0]-pieces[1])
    total=sp.expand(sum(terms.values()))
    expected={-2:sp.Integer(0),-1:-sp.Rational(1,12),
              0:sp.Rational(1,72)+(2*h-h*h)*L/12+(11*h*h-19*h)/72}
    for power,value in expected.items():assert sp.expand(total.coeff(e,power)-value)==0
    assert not total.coeff(e,-1).has(h,L)
    assert sp.expand(terms[0].coeff(e,-1)+(h*h-2*h+2)/12)==0
    assert sp.expand(terms[1].coeff(e,-1)-(h-1)**2/12)==0
    wrong=sp.expand(sp.sympify(moments["remaining0_hat_degree2"])+sp.sympify(moments["remaining1_hat_degree2"]))
    assert wrong.coeff(e,-1)==-sp.Rational(1,8)
    return {"schema":"stage30-chiral-fermion-edge-independent-integral-review-v1",
        "original_input":"-1/2 times hat(k)^2*bar(k)^2/[(k^2)^3*(k+p)^2] times the exact original massless self-energy bubble at k; proper CT is +1/(2 epsilon) times the same outer numerator",
        "external_momenta":"scalar output zero; full continued p with p^2>0",
        "rank_two_Gaussian":str(rank_two),"rank_four_Gaussian":str(rank_four),
        "exact_hatted_dimension":"-2 epsilon",
        "all_separate_forest_moments":moments,
        "bare_coefficients":{str(p):str(sp.factor(terms[1].coeff(e,p))) for p in (-2,-1,0)},
        "proper_counterterm_coefficients":{str(p):str(sp.factor(terms[0].coeff(e,p))) for p in (-2,-1,0)},
        "complete_coefficients":{str(p):str(sp.factor(total.coeff(e,p))) for p in (-2,-1,0)},
        "nonlocal_poles_cancel":True,"finite_local_coefficient":"1/72",
        "omitting_rank_four_subtraction_changes_pole":"-1/8 instead of -1/12",
        "infrared_radial_powers":{"outer_k_soft_with_inner_bubble":"1-4 epsilon","outer_k_plus_p_soft":"1-2 epsilon","proper_cograph_soft":"1-2 epsilon"},
        "common_reduced_Gamma_strip":"0 < Re(epsilon) < 1/2; original inner tensor first defined meromorphically",
        "scope":"Independent scalar integral and strict forest review. Original graph weights, four flavour classes, source partners and lower operations require the separate literal graph packet. No complete Q2 is inferred.",
        "all_checks_pass":True}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--check",action="store_true")
    args=p.parse_args();data=certificate();encoded=json.dumps(data,indent=2,sort_keys=True)+"\n"
    file=Path(__file__).with_suffix(".json")
    if args.check:assert file.read_text()==encoded,"chiral fermion-edge integral review changed"
    else:file.write_text(encoded)
    print(json.dumps({"all_checks_pass":True,"separate_forest_moments":4,"source_simple_pole":"-1/12","finite_local_coefficient":"1/72"},sort_keys=True))


if __name__=="__main__":main()
