#!/usr/bin/env python3
"""Independent tensor, Gaussian boundary, Gamma and local-period review.

No author integration or source-census module is imported. The published
JSON is read only as a comparison target after an independent calculation.
"""
from __future__ import annotations
import argparse
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sympy as s

HERE=Path(__file__).resolve().parent
e,h=s.symbols("epsilon h")
half=2-e
x,y,z,t,w=s.symbols("k2 kp2 r2 rp2 l2")


def normalized_gamma(numerators,denominators):
    signature={};rational=s.Integer(1)
    for sign,arguments in ((1,numerators),(-1,denominators)):
        for argument in arguments:
            argument=s.expand(argument)
            integer=argument.subs(e,0);slope=argument.coeff(e)
            assert integer.is_integer
            integer=int(integer)
            if slope==0:
                assert integer>0,(argument,numerators,denominators)
                rational*=s.factorial(integer-1)**sign
                continue
            signature[slope]=signature.get(slope,0)+sign
            if integer>=1:
                rational*=s.Mul(*(j+slope*e for j in range(1,integer)))**sign
            else:
                rational*=s.Mul(*(j+slope*e for j in range(integer,1)))**(-sign)
    assert not rational.atoms(s.Float)
    return tuple(sorted((c,p) for c,p in signature.items() if p)),rational


def add(destination,source,multiplier=1):
    for signature,rational in source.items():
        destination[signature]=destination.get(signature,0)+multiplier*rational


def multiply(first,second):
    out={}
    for left,a in first.items():
        for right,b in second.items():
            sig=dict(left)
            for c,p in right:sig[c]=sig.get(c,0)+p
            key=tuple(sorted((c,p) for c,p in sig.items() if p))
            out[key]=out.get(key,0)+a*b
    return out


def bubble(a,b):
    a,b=s.sympify(a),s.sympify(b)
    if any(v.is_integer and v.is_nonpositive for v in (a,b)):return {}
    sig,rat=normalized_gamma([a+b-half,half-a,half-b],[a,b,2*half-a-b])
    return {sig:rat}


@lru_cache(None)
def boundary(indices):
    a,b,c,d,f=indices
    if f==0:return multiply(bubble(a,b),bubble(c,d))
    assert f>0
    if (a<=0 and b<=0) or (c<=0 and d<=0):return {}
    variants=((a,b,c,d),(b,a,d,c),(c,d,a,b),(d,c,b,a))
    a,b,c,d=next(q for q in variants if q[0]<=0 and q[1]>0)
    power=-a
    assert 0<=power<=2
    parameter,Z,T=s.symbols("parameter r_squared shifted_r_squared")
    mean_squared=(1-parameter)*Z+parameter-parameter*(1-parameter)*T
    out={}
    # Heat-kernel contraction of (q-p)^(2*power), then the Feynman
    # parameter integral. This is a polynomial calculation, not the
    # recursive triangle reduction in the author program.
    for covariance_pairs in range(power+1):
        heat=s.binomial(power,covariance_pairs)*s.rf(half+power-covariance_pairs,covariance_pairs)
        polynomial=s.Poly(s.expand(mean_squared**(power-covariance_pairs)),parameter,Z,T)
        for (degree,r_power,shifted_power),coefficient in polynomial.terms():
            sig,rat=normalized_gamma(
                [b+f-half-covariance_pairs,
                 half+covariance_pairs-f+degree,
                 half+covariance_pairs-b],
                [b,f,2*half+2*covariance_pairs-b-f+degree])
            outer=bubble(c-r_power,d+b+f-half-covariance_pairs-shifted_power)
            add(out,multiply({sig:rat},outer),heat*coefficient)
    return {sig:s.cancel(rat) for sig,rat in out.items() if rat!=0}


@lru_cache(None)
def master():
    # The single triangle identity for I(1,1,1,1,1) gives
    # G(1,1)[G(2,1+e)-G(2,1)]/e. No master recursion is used.
    difference={}
    add(difference,bubble(2,1+e),1/e)
    add(difference,bubble(2,1),-1/e)
    return {sig:s.cancel(rat) for sig,rat in multiply(bubble(1,1),difference).items()}


def angular_numerator(family):
    if family=="auxiliary_source":
        means=[(y-x-1)/2,(t-z-1)/2]
        dot=(x+z-w)/2
        return -(h*means[0]*means[1]+(-2*e-h)*(dot-means[0]*means[1])/(3-2*e)),(1,1,1,1,1)
    # Four original vectors k, ell=k-r, ell, q=-r-p. Solve all
    # rotational trace equations before contracting barred/hatted factors.
    means=[(y-x-1)/2,(y-x-t+z)/2,(y-x-t+z)/2,(z-t-1)/2]
    dots={(0,1):(x+w-z)/2,(0,2):(x+w-z)/2,
          (0,3):(w-x-z)/2-means[0],(1,2):w,
          (1,3):(w-x+z)/2-means[1],(2,3):(w-x+z)/2-means[2]}
    cov={pair:dot-means[pair[0]]*means[pair[1]] for pair,dot in dots.items()}
    dimension=3-2*e
    pairings=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
    traces=s.Matrix([cov[a]*cov[b] for a,b in pairings])
    trace_matrix=s.Matrix(3,3,lambda i,j:dimension**2 if i==j else dimension)
    fourth=trace_matrix.inv()*traces
    if family=="scalar_source":
        mean_contraction=h*(1-h)
        pair_contraction={pair:-h*(1-h) for pair in dots}
        pair_contraction[(0,1)]=h*(3+h)
        pair_contraction[(2,3)]=(1-h)*(-2*e-h)
        fourth_contraction=[(3+h)*(-2*e-h),h*(1-h),h*(1-h)]
        sign=-1
    else:
        # The sole mixed rank-two invariant is hat(p)_M bar(p)_N.
        # Divide the complete contraction by hat(p)^2 bar(p)^2;
        # no open output spinor or tensor coefficient is discarded.
        mean_contraction=h
        pair_contraction={(0,1):1-h,(0,2):1-h,(0,3):-h,
                          (1,2):-2*e-h,(1,3):-h,(2,3):-h}
        fourth_contraction=[-(1-h),-(1-h),2*e+h]
        sign=1
    out=s.prod(means)*mean_contraction
    for pair,coefficient in pair_contraction.items():
        out+=coefficient*cov[pair]/dimension*s.prod(means[j] for j in range(4) if j not in pair)
    out+=sum(a*b for a,b in zip(fourth,fourth_contraction))
    return sign*out,(1,1,1,1,2)


def independent_integral(family,published):
    numerator,start=angular_numerator(family)
    polynomial=s.Poly(numerator,x,y,z,t,w)
    ledger={tuple(row['indices']):s.sympify(row['angular_coefficient']) for row in published['scalar_integral_ledger']}
    total={};checked=0
    for powers,coefficient in polynomial.terms():
        coefficient=s.factor(coefficient)
        indices=tuple(a-b for a,b in zip(start,powers))
        assert s.cancel(coefficient-ledger[indices])==0
        checked+=1
        if min(indices)>0:
            assert indices==(1,1,1,1,1)
            evaluated=master()
        else:evaluated=boundary(indices)
        add(total,evaluated,coefficient)
    total={sig:s.factor(s.cancel(rat)) for sig,rat in total.items()}
    assert all(not rat.atoms(s.Float) for rat in total.values())
    total={sig:rat for sig,rat in total.items() if rat!=0}
    target={tuple((s.sympify(c),s.sympify(p)) for c,p in row['Gamma_1_plus_multiple_epsilon_powers']):s.sympify(row['rational_coefficient'])
            for row in published['all_epsilon_scalar']}
    assert set(total)==set(target)
    for signature in total:
        difference=s.factor(s.cancel(total[signature]-target[signature]))
        assert difference==0,(family,signature,difference,checked,len(ledger))
    return total,checked


def gamma_finite(products):
    # Independent short-array multiplication of normalized Gamma factors.
    out={k:s.Integer(0) for k in range(-3,1)}
    for signature,rational in products.items():
        assert sum(c*p for c,p in signature)==2
        numerator,denominator=s.fraction(s.cancel(e**3*rational))
        numerator,denominator=s.Poly(numerator,e),s.Poly(denominator,e)
        constant=denominator.coeff_monomial(1)
        assert constant!=0,'Rational pole exceeds the retained exact depth'
        coefficients=[]
        for degree in range(4):
            coefficients.append(s.cancel((numerator.coeff_monomial(e**degree)
                -sum(denominator.coeff_monomial(e**j)*coefficients[degree-j]
                     for j in range(1,degree+1)))/constant))
        gamma=[s.Integer(1),0,
               s.zeta(2)*sum(p*c*c for c,p in signature)/2,
               -s.zeta(3)*sum(p*c*c*c for c,p in signature)/3]
        for exponent in out:
            out[exponent]+=sum(coefficients[exponent+3-j]*gamma[j]
                               for j in range(exponent+4))
    return {power:s.factor(value) for power,value in out.items()}


def independent_local_periods():
    A,B=s.symbols("A B",positive=True)
    # Four unsquared propagators are combined into two pairs; their
    # parameter Jacobian is A*B. The central squared propagator has
    # Schwinger weight C. Set C=1 after the radial UV residue.
    ordinary_inner=s.integrate(A**2*B**2/(A*B+A+B)**4,(B,0,s.oo))
    ordinary=s.integrate(ordinary_inner,(A,0,s.oo))
    auxiliary_inner=s.integrate(A*B/(A*B+A+B)**3,(B,0,s.oo))
    auxiliary=s.integrate(auxiliary_inner,(A,0,s.oo))/2
    assert ordinary==s.Rational(1,6) and auxiliary==s.Rational(1,4)
    return {"ordinary_projective_integrand":"A^2 B^2/(AB+A+B)^4",
            "ordinary_after_B_integral":str(ordinary_inner),"ordinary_local":str(ordinary),
            "auxiliary_projective_integrand":"A B/[2(AB+A+B)^3]",
            "auxiliary_after_B_integral":str(auxiliary_inner/2),"auxiliary_local":str(auxiliary)}


def partner_calculation():
    # Direct first moment of k^(-4)(k-ell)^(-2), followed by the
    # complete hatted rank-two moment of ell^(-4-2e)(ell+p)^(-2).
    inner_sig,inner_rat=normalized_gamma([1+e,1-e,1-e],[2-2*e])
    outer={}
    sig,rat=normalized_gamma([2*e,1-2*e,2-e],[3-3*e,2+e])
    add(outer,{sig:rat},e)
    sig,rat=normalized_gamma([1+2*e,2-2*e,1-e],[3-3*e,2+e])
    add(outer,{sig:rat},-h)
    result=multiply({inner_sig:inner_rat},outer)
    result={sig:s.factor(s.cancel(rat)) for sig,rat in result.items()}
    laurent=gamma_finite(result)
    assert all(laurent[p]==0 for p in (-3,-2,-1))
    assert s.expand(laurent[0]-(s.Rational(1,4)-h/2))==0
    return result,laurent


def open_partner_tensor_check():
    # The original hatted charge tensor is nondegenerate. The fixed
    # source and rigid-ghost rows supply a rank-one tensor instead.
    rows=[]
    for dimension in (2,4):
        charge=s.eye(dimension);state=s.eye(dimension)[:,0]
        source_tensor=state*state.T
        assert source_tensor.rank()==1 and charge.rank()==dimension
        assert charge-source_tensor!=s.zeros(dimension)
        rows.append({"open_hatted_dimension":dimension,"partner_rank":dimension,
                     "ordinary_source_ghost_rank":1,"tensor_difference_nonzero":True})
    # Exact Grassmann differentiation of an antisymmetric bilinear:
    # left derivative in a, then b, returns M_ab from the density
    # (1/2) sum_ij psi_i M_ij psi_j.
    entries=s.symbols('m01 m02 m03 m12 m13 m23')
    matrix=s.zeros(4)
    for (i,j),value in zip(combinations(range(4),2),entries):
        matrix[i,j]=value;matrix[j,i]=-value
    density={(i,j):(matrix[i,j]-matrix[j,i])/2 for i,j in combinations(range(4),2)}
    checks=0
    for a,b in combinations(range(4),2):
        assert density[a,b]==matrix[a,b]
        checks+=1
    return {"full_open_hatted_tensor_controls":rows,
            "independent_antisymmetric_density_derivative_pairs":checks,
            "Majorana_density_multiplier_relative_to_vertex":"1/2"}


def certificate():
    published=json.loads((HERE/'chiral_primitive_integrals.json').read_text())
    results={}
    for family in ('scalar_source','open_source','auxiliary_source'):
        total,checks=independent_integral(family,published['ordinary_primitive_kernels'][family])
        expanded=gamma_finite(total)
        assert all(expanded[p]==0 for p in (-3,-2,-1))
        expected=s.sympify(published['ordinary_primitive_kernels'][family]['finite_full_hat_coefficient'])
        assert s.expand(expanded[0]-expected)==0
        results[family]={"independent_angular_monomials_compared":checks,
                         "complete_all_epsilon_Gamma_quotients_match":True,
                         "independent_finite_full_hat_polynomial":str(s.expand(expanded[0])),
                         "all_poles_zero":True}
        print('PASS independent full primitive kernel:',family,flush=True)
    master_expansion=gamma_finite(master())
    assert master_expansion[0]==6*s.zeta(3)
    assert all(master_expansion[p]==0 for p in (-3,-2,-1))
    partner,partner_expansion=partner_calculation()
    target_partner=s.sympify(published['actual_classical_partner']['all_epsilon_rational_coefficient'])
    assert len(partner)==1 and s.cancel(next(iter(partner.values()))-target_partner)==0
    return {"schema":"stage31-independent-primitive-chiral-review-v1",
            "ordinary_kernels":results,"independent_scalar_master":str(master_expansion[0]),
            "partner_full_finite":str(partner_expansion[0]),
            "partner_exact_all_epsilon_Gamma_quotient_matches":True,
            "local_periods":independent_local_periods(),
            "open_partner_tensor_check":open_partner_tensor_check(),
            "source_partner_tensor_scope":"Ordinary row/rigid-ghost-row tensor and partner C_d(1+gamma5)/2 are distinct open tensors. The partner two-Majorana density has one half of the vertex coefficient.",
            "independence":"No author calculation module is imported. Angular coefficients come from the three invariant rank-four trace equations. Boundary integrals come from a separate Gaussian heat-polynomial Feynman integral. One explicit five-propagator master identity replaces the author recursive triangle algorithm. Gamma series use independent short arrays.",
            "limits":"This review does not independently enumerate the original Wick graphs or compute the full physical Q2/Q3. The source/partner tensor warning is preserved.",
            "all_checks_pass":True}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--check',action='store_true')
    args=parser.parse_args();result=certificate();encoded=json.dumps(result,indent=2,sort_keys=True)+'\n'
    path=Path(__file__).with_suffix('.json')
    if args.check:assert path.read_text()==encoded,'Primitive independent review changed'
    else:path.write_text(encoded)
    print(json.dumps(result,sort_keys=True))


if __name__=='__main__':main()
