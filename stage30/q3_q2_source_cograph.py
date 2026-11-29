#!/usr/bin/env python3
"""Independent original-Majorana audit of the overlapping source cograph.

Calculates the original source-CT polynomial factor, all four remaining
Wick attachments per active source pair, the full open matrix bubble,
and the six-term colour identity using antisymmetry alone.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import permutations,product
import json
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage28"))
import chiral_open_selfenergy as ORIGINAL
CV=ORIGINAL.CV


def sign(word):
    return (-1)**sum(a>b for j,a in enumerate(word) for b in word[j+1:])


def normalize_colour(triples):
    possibilities=[]
    for exchange in (False,True):
        named=[tuple(("y" if x=="x" else "x" if x=="y" else x) if exchange else x for x in triple) for triple in triples]
        if any(len(set(triple))<3 for triple in named):return 0,()
        factor=sp.prod(sign(triple) for triple in named)
        monomial=tuple(sorted(tuple(sorted(triple)) for triple in named))
        possibilities.append((monomial,int(factor)))
    smallest=min(row[0] for row in possibilities)
    values={factor for monomial,factor in possibilities if monomial==smallest}
    if len(values)>1:return 0,()
    return values.pop(),smallest


def add_colour(result,coefficient,triples):
    factor,key=normalize_colour(triples)
    if coefficient*factor:result[key]+=Fraction(coefficient)*factor


def colour_identity():
    pairs=(("A","B","E",1),("A","E","B",-1),("B","E","A",1))
    records=[]
    for adot,bdot,edot,cdot in product(range(2),repeat=4):
        dots={"A":adot,"B":bdot,"E":edot}
        actual=defaultdict(Fraction);expected=defaultdict(Fraction)
        for a,b,e,grade in pairs:
            first=Fraction(grade,2)*int(CV.EPS_DOWN[dots[b],dots[e]])*int(dots[a]==cdot)
            second=-Fraction(grade,2)*int(CV.EPS_DOWN[dots[a],dots[e]])*int(dots[b]==cdot)
            add_colour(actual,first,((a,"C","x"),(b,"y","x"),("y","D",e)))
            add_colour(actual,second,((a,"y","x"),(b,"C","x"),("y","D",e)))
            common=Fraction(grade,2)*int(CV.EPS_DOWN[dots[a],dots[b]])*int(dots[e]==cdot)
            add_colour(expected,common,((a,"D","x"),(b,"y","x"),(e,"C","y")))
            add_colour(expected,common,((a,"y","x"),(b,"D","x"),(e,"C","y")))
        actual={key:value for key,value in actual.items() if value}
        expected={key:value for key,value in expected.items() if value}
        assert actual==expected,(adot,bdot,edot,cdot,actual,expected)
        records.append({"source_and_output_dotted_indices":[adot,bdot,edot,cdot],
                        "formal_antisymmetric_colour_terms":[{"coefficient":str(value),"factors":key} for key,value in sorted(actual.items())]})
    return records


def literal_attachments():
    result=[]
    for external in (0,1):
        total=sp.Integer(0)
        internal=1-external
        for entry in (3,5):
            other=8-entry
            order=[internal,entry,2,other,external]
            wick=sign(order)
            colour=1 if entry==3 else -1
            coefficient=-sp.Rational(1,4)*sp.Rational(1,2)*wick*colour
            total+=coefficient
            result.append({"external_CT_slot":external,"internal_CT_slot":internal,
                           "original_action_internal_fermion_slot":entry,
                           "original_Wick_permutation":order,"Wick_sign":wick,
                           "original_colour_orientation_sign":colour,
                           "source_CT_direct_coefficient":"-1/4","Majorana_action_half":"1/2",
                           "coefficient_before_open_bubble":str(coefficient)})
        assert total==(sp.Rational(1,4) if external==0 else -sp.Rational(1,4))
    return result


def polynomial_derivatives():
    # Differentiate the original ordered pair polynomial.  This
    # independently verifies that its direct coefficient is -1/4,
    # without a second factor 1/2 for two identical Majorana fields.
    u=sp.symbols("u0:4");v=sp.symbols("v0:4")
    polynomial=defaultdict(lambda:sp.Integer(0))
    for i,j in product(range(4),repeat=2):
        if i==j:continue
        polynomial[tuple(sorted((i,j)))]+=-sp.Rational(1,4)*u[i]*v[j]*(1 if i<j else -1)
    def derivative(poly,index):
        answer=defaultdict(lambda:sp.Integer(0))
        for word,value in poly.items():
            for position,element in enumerate(word):
                if element==index:answer[word[:position]+word[position+1:]]+=(-1)**position*value
        return dict(answer)
    for c,d in product(range(4),repeat=2):
        actual=derivative(derivative(polynomial,c),d).get((),0)
        assert sp.expand(actual+sp.Rational(1,4)*(u[c]*v[d]-u[d]*v[c]))==0
    return 16


def matrix_replay(hats,state_number):
    hat=ORIGINAL.hats(hats);hs=hat[0].rows
    state=sp.eye(hs)[:,0] if state_number==0 else sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(hs-2))
    charge=sp.kronecker_product(CV.C4,sp.eye(hs))
    gamma=[sp.kronecker_product(g,sp.eye(hs)) for g in CV.GAMMA]+[sp.kronecker_product(CV.G5,g) for g in hat]
    assert CV.C4.inv()[2:4,2:4]==CV.EPS_DOWN
    entries=0
    for M in range(4,len(gamma)):
        direct=sum((g*gamma[M]*g for g in gamma),sp.zeros(charge.rows))
        assert direct==(2+hats)*gamma[M]
        for mu,nu in product(range(len(gamma)),repeat=2):
            # Literal two original propagators and the action vertex.
            first=-sp.I*gamma[mu]*charge.inv()
            second=sp.I*gamma[nu]*charge.inv()
            actual=first*(charge*gamma[M])*second.T
            expected=gamma[mu]*gamma[M]*gamma[nu]*charge.inv()
            assert actual==expected
            symmetric=(gamma[mu]*gamma[M]*gamma[nu]+gamma[nu]*gamma[M]*gamma[mu])/2
            target=int(mu==nu)*gamma[M]-int(mu==M)*gamma[nu]-int(nu==M)*gamma[mu]
            assert symmetric==target
            entries+=2*charge.rows**2
        for N,R in product(range(4,len(gamma)),repeat=2):
            for internal_dot,spectator_dot in product(range(2),repeat=2):
                inside=sp.kronecker_product(sp.eye(4)[2+internal_dot,:],state.T)*gamma[N]*gamma[R]
                spectator=sp.kronecker_product(sp.eye(4)[2+spectator_dot,:],state.T)
                actual=(-2*inside*gamma[M]*charge.inv()*spectator.T)[0]
                blade=sp.zeros(hs)
                indices=(M-4,N-4,R-4)
                if len(set(indices))==3:
                    for ordering in permutations(range(3)):
                        blade+=sp.Rational(sign(ordering),6)*hat[indices[ordering[0]]]*hat[indices[ordering[1]]]*hat[indices[ordering[2]]]
                target=2*CV.EPS_DOWN[internal_dot,spectator_dot]*(state.T*blade*state)[0]
                assert actual==target
                entries+=1
    # The external counterterm row remains a complete spinor row.
    for N,R,dot in product(range(4,len(gamma)),range(4,len(gamma)),range(2)):
        row=sp.kronecker_product(sp.eye(4)[2+dot,:],state.T)*gamma[N]*gamma[R]
        expected=sp.kronecker_product(sp.eye(4)[2+dot,:],state.T*hat[N-4]*hat[R-4])
        assert row==expected
        entries+=charge.rows
    return {"hat_directions":hats,"original_constant_state":state_number,
            "full_open_entries_checked":entries,
            "original_propagator_chain":"P(k)(C gamma_hat_M)P^T(p-k)=slash(k) gamma_hat_M slash(k-p) C^-1",
            "dotted_inverse_charge":"EPS_DOWN, not EPS_UP",
            "integrated_retained_constant_chain":"+2 EPS_DOWN[internal_dot,spectator_dot]*(s0^T Chat Gamma_[MNR]s0)",
            "external_rank_two_row_retained":True}


def run():
    e=sp.Symbol("epsilon")
    beta0=sp.gamma(1-e)**2/sp.gamma(2-2*e)
    beta2=sp.gamma(2-e)**2/sp.gamma(4-2*e)
    assert sp.simplify(sp.expand_func(beta2/beta0)-(1-e)/(2*(3-2*e)))==0
    points=[matrix_replay(hats,state) for hats,state in product((1,3),(0,1))]
    return {"schema":"stage30-independent-original-overlapping-source-cograph-v1",
            "source_counterterm":"-g^2/[4(16*pi^2)epsilon] sum_x F_aXx F_bYx (row_a,NR Lambda^X)(row_b,NR Lambda^Y), with N,R hatted; its crossed amputated kernel comes from differentiating this polynomial",
            "ordered_polynomial_derivative_checks":polynomial_derivatives(),
            "literal_remaining_attachments":literal_attachments(),"open_matrix_replays":points,
            "exact_full_continued_matrix_integral":"-2 exp(EulerGamma epsilon)*(mu^2/p^2)^epsilon Gamma(epsilon)B(2-epsilon,2-epsilon)/(16*pi^2) * [p^2 gamma_hat_M-hat(p)_M slash(p)]C_d^-1",
            "specified_hat_p_zero_matrix_integral":"-2 p^2 exp(EulerGamma epsilon)*(mu^2/p^2)^epsilon Gamma(epsilon)B(2-epsilon,2-epsilon) gamma_hat_M C_d^-1/(16*pi^2)",
            "first_external_CT_leg":"+1/2 EPS_DOWN[b,e] delta[a,c] F_aCx F_byx F_yDe",
            "second_external_CT_leg":"-1/2 EPS_DOWN[a,e] delta[b,c] F_ayx F_bCx F_yDe",
            "source_pair_grades":"(A,B;E):+1, (A,E;B):-1, (B,E;A):+1",
            "all_open_dotted_colour_identities":colour_identity(),
            "complete_relative_scalar":"+p^2 exp(EulerGamma epsilon)*(mu^2/p^2)^epsilon Gamma(epsilon)B(2-epsilon,2-epsilon)/[2epsilon], in units g^3/(16*pi^2)^2 times the full unreduced original source colour/dotted bracket and its open rank3/rank2 tensor",
            "colour_assumptions":"Only total antisymmetry of each F_abc and exchange of the two summed dummy indices. No Jacobi identity, Casimir reduction, colour trace or fixed external-colour choice.",
            "scope":"Independent sign, factor and open matrix integral for the overlapping source counterterm cograph. Its full continued matrix is recorded; the simple scalar coefficient uses the specified hat(p)=0 external kinematics. This does not by itself evaluate the other p^2 graph terms or identify a physical Q2/current.",
            "all_pass":True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"independent source cograph certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":True,"full_open_replays":4,"ordered_source_derivative_checks":16,
                      "remaining_original_attachments_per_pair":4,"full_dotted_colour_identities":16,
                      "open_entries":sum(row["full_open_entries_checked"] for row in report["open_matrix_replays"])}))


if __name__=="__main__":main()
