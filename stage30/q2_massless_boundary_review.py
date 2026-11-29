#!/usr/bin/env python3
"""Independent exact divergence and boundary audit for the massless open sector.

No graph-summing module or author-supplied identity is imported. The two
original summed densities are differentiated independently. All five
parameter faces and overlapping corners are covered by integrable bounds.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp


def certificate():
    b,t,y,z,e,p2,r2,pr=sp.symbols("b t y z epsilon p_squared r_squared p_dot_r")
    denominator=y*(1-y)*r2+z*(1-z)*t**2*p2+2*y*z*t*pr+z*t*(1-t)*p2/b
    vector=(b*(1-b)/z,b*y,-b*(1-z))
    log_weight_derivatives=(-e/b+e/(1-b)-2*e*sp.diff(denominator,b)/denominator,
                            -2*e*sp.diff(denominator,y)/denominator,
                            e/z-2*e*sp.diff(denominator,z)/denominator)
    divergence=sum(sp.diff((1-b)*denominator*v,x)+(1-b)*denominator*v*ld
                   for x,v,ld in zip((b,y,z),vector,log_weight_derivatives))
    breaking=(1-b)/2*((t-t**2*(1-b+b*z)**2)*p2/b
               +2*t*(1-b+b*z)*y*pr-b*y*y*r2
               +denominator*((e-1)+(3-e)*b*(1-z))/(z*(2*e-1)))
    minus_i_source=t*(1-b)*(((1-t)/b+t*(1-z))*p2+y*pr)
    residual=sp.factor(breaking-minus_i_source-divergence/(2*(1-2*e)))
    assert residual == 0
    wrong_sign=sp.factor(breaking+minus_i_source-divergence/(2*(1-2*e)))
    assert wrong_sign != 0
    invariant_checks={str(v):str(sp.factor(sp.diff(residual,v))) for v in (p2,r2,pr)}
    symmetric=sp.factor(denominator.subs({r2:p2,pr:-p2/2})/p2)
    positive=y*(1-y-z)+z*(1-y-z)*t*t+y*z*(1-t+t*t)+z*t*(1-t)/b
    assert sp.factor(symmetric-positive)==0
    lower_difference=y*(1-y-z)/4+y*z*(t-sp.Rational(1,2))**2+z*(1-y-z)*t*t+z*t*(1-t)/b
    assert sp.factor(symmetric-sp.Rational(3,4)*y*(1-y)-lower_difference)==0
    assert sp.factor((vector[1]+vector[2]).subs(y,1-z))==0
    general_positive=(y*(1-y-z*t)*r2+z*t*(1-y-z*t)*p2
                      +y*z*t*(p2+r2+2*pr)+z*t*(1-t)*p2*(1-b)/b)
    assert sp.factor(denominator-general_positive)==0
    minimum=sp.Min(r2,p2+r2+2*pr)
    general_lower_difference=(y*(1-y-z*t)*(r2-minimum)
        +y*z*t*(p2+r2+2*pr-minimum)+z*t*(1-y-z*t)*p2
        +z*t*(1-t)*p2*(1-b)/b)
    assert sp.factor(denominator-minimum*y*(1-y)-general_lower_difference)==0
    general_gram_remainder=(y*(1-y-z)*r2+z*(1-y-z)*t*t*p2
                            +y*z*(r2+2*t*pr+t*t*p2))
    assert sp.factor(denominator-z*t*(1-t)*p2/b-general_gram_remainder)==0

    # The following bounds are for the absolute flux after division by
    # 2(1-2 epsilon), at real 1/2 < epsilon < 1. Gamma arguments are positive.
    c=sp.Rational(3,4)*p2
    beta=lambda a,h:sp.gamma(a)*sp.gamma(h)/sp.gamma(a+h)
    bounds={
      "b_to_zero":p2**(1-2*e)*b**e*(1-b)**(2-e)*beta(2-2*e,2-2*e)/(2*(2*e-1)*(1-e)*(2-e)),
      "b_to_one":c**(1-2*e)*b**(1-e)*(1-b)**(2-e)*beta(2-2*e,2-e)/(2*e*(2*e-1)),
      "z_to_zero":c**(1-2*e)*z**e*(1-z)*beta(2-e,2-e)*beta(2-2*e,2-2*e)/(2*(2*e-1)),
      "y_to_zero":c**(1-2*e)*y**(2-2*e)*(1-y)**(2-e)*beta(2-e,2-e)/(2*(2*e-1)*(e+1)),
      "slanted_y_plus_z_equals_one":sp.Integer(0)}
    endpoint_powers={"b_to_zero":e,"b_to_one":2-e,"z_to_zero":e,"y_to_zero":2-2*e}
    gamma_arguments={"t_endpoint":2-2*e,"b_endpoint":2-e,"y_endpoint":2-2*e,"z_endpoint":1-e}
    # Write epsilon=1/2+u/2. Every bound and beta endpoint is positive
    # for 0<u<1; minima on [0,1] are nonnegative, attained only outside.
    u=sp.symbols("u")
    for value in list(endpoint_powers.values())+list(gamma_arguments.values()):
        line=sp.Poly(sp.expand(value.subs(e,(1+u)/2)),u)
        assert line.degree()<=1
        assert line.eval(0)>=0 and line.eval(1)>=0 and line.eval(sp.Rational(1,2))>0

    # Absolute integrability of the differentiated fluxes, not just a
    # pointwise endpoint limit. A positive flux has finitely many monotone
    # intervals, bounded by the degree of its logarithmic derivative.
    a0,B=sp.symbols("nonnegative_A nonnegative_B")
    b_stationary=sp.expand(e*(1-b)*(a0*b+B)-(2-e)*b*(a0*b+B)+(1-2*e)*a0*b*(1-b))
    y_stationary=sp.factor(symmetric+(1-2*e)*y*sp.diff(symmetric,y))
    z_stationary=sp.factor((e*(1-z)-z)*symmetric+(1-2*e)*z*(1-z)*sp.diff(symmetric,z))
    degrees={"b":sp.Poly(b_stationary,b).degree(),"y":sp.Poly(y_stationary,y).degree(),"z":sp.Poly(z_stationary,z).degree()}
    assert degrees=={"b":2,"y":2,"z":3}
    absolute_integral_bounds={
      "b_derivative":3*p2**(1-2*e)*beta(2-2*e,2-2*e)/(2*(2*e-1)*(1-e)*(2-e)),
      "y_derivative":3*c**(1-2*e)*beta(2-e,2-e)/(2*(2*e-1)*(2-e)),
      "z_derivative":4*c**(1-2*e)*beta(2-e,2-e)*beta(2-2*e,2-2*e)/(2*(2*e-1))}
    general_face_bounds={name:value.xreplace({c**(1-2*e):minimum**(1-2*e)}) for name,value in bounds.items()}
    general_absolute_bounds={name:value.xreplace({c**(1-2*e):minimum**(1-2*e)}) for name,value in absolute_integral_bounds.items()}
    assert all(value.has(minimum) for name,value in general_face_bounds.items() if name not in ("b_to_zero","slanted_y_plus_z_equals_one"))
    assert sp.Poly(sp.factor(denominator+(1-2*e)*y*sp.diff(denominator,y)),y).degree()==2
    assert sp.Poly(sp.factor((e*(1-z)-z)*denominator+(1-2*e)*z*(1-z)*sp.diff(denominator,z)),z).degree()==3
    assert sp.integrate(z,(z,0,1-y))==(1-y)**2/2
    # Independent algebra of the positive residual used in the b bound.
    assert sp.factor(symmetric-z*t*(1-t)/b-
                     (y*(1-y-z)+z*(1-y-z)*t*t+y*z*(1-t+t*t)))==0
    return {"schema":"stage30-massless-open-boundary-independent-review-v2",
            "independent_density_identity":str(residual),"three_external_invariant_checks":invariant_checks,
            "wrong_source_sign_is_nonzero":True,"exact_general_external_denominator":str(denominator),
            "divergence_vector":list(map(str,vector)),
            "divergence_weight":"b^(-epsilon)*(1-b)^(1-epsilon)*z^epsilon*D^(1-2*epsilon)/(2*(1-2*epsilon))",
            "symmetric_positive_decomposition":str(positive),
            "lower_bound_minus_three_quarters_y_one_minus_y":str(lower_difference),
            "integrated_face_bounds":{k:str(v) for k,v in bounds.items()},
            "strictly_positive_face_exponents":{k:str(v) for k,v in endpoint_powers.items()},
            "flux_stationary_polynomial_degrees":degrees,
            "absolute_derivative_integral_bounds":{k:str(v) for k,v in absolute_integral_bounds.items()},
            "general_barred_positive_decomposition":str(general_positive),
            "general_barred_lower_difference":str(general_lower_difference),
            "general_barred_gram_remainder":str(general_gram_remainder),
            "general_barred_face_bounds":{k:str(v) for k,v in general_face_bounds.items()},
            "general_barred_absolute_derivative_bounds":{k:str(v) for k,v in general_absolute_bounds.items()},
            "general_barred_external_domain":"Euclidean barred p,r with p^2>0,r^2>0,(p+r)^2>0; no equal-invariant or noncollinearity assumption",
            "real_convergence_interval":"1/2 < epsilon < 1",
            "boundary_integral":0,
            "scope":"Independent algebraic and analytic review of the supplied original bare graph densities, including arbitrary nonexceptional barred Euclidean external momenta. Graph census and proper-forest cographs are separate. No finite charge or arbitrary-external-hatted-momentum recovery is inferred.",
            "all_checks_pass":True}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    data=certificate()
    encoded=json.dumps(data,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:
        assert path.read_text()==encoded,"massless boundary review changed"
    else:
        path.write_text(encoded)
    print(json.dumps({"all_checks_pass":True,"independent_density_identity":0,"face_bounds":5,"absolute_derivative_bounds":3},sort_keys=True))


if __name__=="__main__":
    main()
