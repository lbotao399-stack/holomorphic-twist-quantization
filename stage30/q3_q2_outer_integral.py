#!/usr/bin/env python3
"""Independent integration of the open two-loop explicit mixed numerator.

Starts from the supplied original inner kernel, derives the outer tensor
Gaussian and parameter changes, and evaluates its convergent logarithmic
coefficient at a nonexceptional symmetric point. No q2 result is imported.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import mpmath as mp
import sympy as sp


def run():
    checks={}
    def equal(name,left,right=0):
        checks[name]=sp.simplify(left-right)==0
        assert checks[name],(name,left,right)
    e=sp.Symbol("epsilon")
    a,b,t,y,z=sp.symbols("a b t y z",positive=True)
    p2,r2,pr,q2,pq,qr=sp.symbols("p2 r2 p_dot_r q2 p_dot_q q_dot_r")
    inner=a*(1-a)*p2+b*(1-b)*q2+2*a*b*pq
    completed=b*(1-b)*(q2+2*t*pq+t**2*p2+t*(1-t)*p2/b)
    equal("inner_original_quadratic_completion",inner.subs(a,(1-b)*t),completed)
    h2=y*y*r2+z*z*t*t*p2-2*y*z*t*pr
    delta=y*(1-y)*r2+z*(1-z)*t*t*p2+2*y*z*t*pr+z*t*(1-t)*p2/b
    before=q2-2*y*qr+2*z*t*pq+y*r2+z*(t*t*p2+t*(1-t)*p2/b)
    after=q2-2*y*qr+2*z*t*pq+h2+delta
    equal("outer_original_quadratic_completion",before,after)
    exponent=3+e
    gaussian=sp.gamma(exponent-(4-2*e)/2-1)/(2*sp.gamma(exponent))
    combined=-2*sp.gamma(1+e)*sp.gamma(3+e)/sp.gamma(1+e)*gaussian
    equal("full_open_Gaussian_Gamma_coefficient",combined,-sp.gamma(2*e))
    equal("mixed_numerator_measure_after_a_change",((a*b)/(b*(1-b))*(1-b)).subs(a,(1-b)*t),t*(1-b))
    norm=sp.integrate(t,(t,0,1))*sp.integrate(1-b,(b,0,1))*sp.integrate(sp.integrate(y,(z,0,1-y)),(y,0,1))
    equal("convergent_mixed_parameter_normalization",norm,sp.Rational(1,24))
    log_z=sp.Rational(1,4)*sp.integrate((1-z)**2*sp.log(z)/2,(z,0,1))
    log_b=sp.Rational(1,12)*sp.integrate((1-b)*sp.log(b),(b,0,1))
    log_one_b=sp.Rational(1,12)*sp.integrate((1-b)*sp.log(1-b),(b,0,1))
    equal("parameter_log_z",log_z,-sp.Rational(11,144))
    equal("parameter_log_b",log_b,-sp.Rational(1,16))
    equal("parameter_log_one_minus_b",log_one_b,-sp.Rational(1,48))
    equal("nonkinematic_log_weight",log_z-log_b-log_one_b,sp.Rational(1,144))

    w,v=sp.symbols("w v",positive=True)
    triangle=w*(1-w)*p2+y*(1-y)*r2+2*w*y*pr
    equal("original_w_equals_z_t_change",delta.subs(z,w/t),triangle+w*(1-t)*(1-b)*p2/b)
    length=(1-y-w)/(1-y)
    bound=w*length*p2
    equal("positive_difference_of_reduced_denominators",triangle-bound,
          y/(1-y)*(w*w*p2+(1-y)**2*r2+2*w*(1-y)*pr))
    # Independent exact b,v integration, obtained by integrating the
    # linear logarithm in v and its polynomial primitive in b.
    large,small=sp.symbols("large small",positive=True)
    primitive_upper=large**2*sp.log(large)/2-large**2/4
    primitive_lower=small**2*sp.log(small)/2-small**2/4
    bv=( (primitive_upper-primitive_lower)/(large-small)
        +large/4+3*small/4-large*sp.log(large)/2-small/2)/small
    reduced=(large*sp.log(large)-small*sp.log(small))/(2*(large-small))
    equal("exact_b_v_integral",bv,reduced)
    equal("equivalent_reduced_logarithmic_kernel",reduced,
          (sp.log(large)+small/(large-small)*sp.log(large/small))/2)

    # At p²=r²=(p+r)²=s, use w=(1-y)t and integrate y exactly.
    s=sp.Symbol("s",positive=True)
    equal("symmetric_triangle_after_w_change",triangle.subs({p2:s,r2:s,pr:-s/2,w:(1-y)*t}),
          s*(1-y)*(y+(1-y)*t*(1-t)))
    equal("symmetric_bound_after_w_change",bound.subs({p2:s,w:(1-y)*t}),s*(1-y)*t*(1-t))
    T,u=sp.symbols("T u",positive=True)
    first=sp.integrate((u-T)*(1-u)*sp.log(u),(u,T,1))/(1-T)**3
    second=T*sp.integrate((1-u)*(sp.log(u)-sp.log(T)),(u,T,1))/(1-T)**3
    integrated=sp.simplify(-sp.Rational(5,36)+first+second)
    elementary=(sp.log(T)/6-sp.log(T)/(6*(1-T)**3)-sp.Rational(1,36)
                -1/(12*(1-T))-1/(6*(1-T)**2))
    equal("exact_remaining_y_integral",integrated,elementary)
    equal("convergent_endpoint_of_final_integrand",sp.limit(elementary,T,0,dir="+"),-sp.Rational(5,18))

    # Rational integration by parts, independently reducing the cubic
    # denominator logarithm to the dilogarithmic first denominator.
    denominator=1-t*(1-t)
    integration_by_parts=(2*t-1)*t*(1-t)*(1+3*denominator)/(6*denominator**2)
    equal("rational_integration_by_parts_derivative",sp.diff(integration_by_parts,t),
          1/denominator**3-2/(3*denominator)-1)
    equal("left_log_boundary",sp.limit(integration_by_parts*sp.log(t*(1-t)),t,0,dir="+"),0)
    equal("right_log_boundary",sp.limit(integration_by_parts*sp.log(t*(1-t)),t,1,dir="-"),0)
    rational1=sp.integrate(1/denominator,(t,0,1))
    rational2=sp.integrate(1/denominator**2,(t,0,1))
    equal("rational_denominator_integral",rational1,2*sp.pi/(3*sp.sqrt(3)))
    equal("rational_squared_denominator_integral",rational2,sp.Rational(2,3)+4*sp.pi/(9*sp.sqrt(3)))
    root=(1+sp.I*sp.sqrt(3))/2
    partial=(root/(1-root*t)-sp.conjugate(root)/(1-sp.conjugate(root)*t))/(root-sp.conjugate(root))
    equal("unit_circle_partial_fraction",partial,1/denominator)
    n=sp.Symbol("n",integer=True,nonnegative=True)
    equal("dilogarithm_integral_series_coefficient",sp.integrate(t**n*sp.log(t),(t,0,1)),-1/(n+1)**2)
    imaginary_dilog=sp.Symbol("imaginary_dilogarithm")
    logarithm1=-4*imaginary_dilog/sp.sqrt(3)
    logarithm3=sp.Rational(2,3)*logarithm1-sp.Rational(5,6)*rational1-rational2/2
    symmetric_J=-sp.Rational(13,144)-rational1/48-rational2/24-logarithm3/24
    equal("exact_symmetric_logarithmic_integral",symmetric_J,
          imaginary_dilog/(9*sp.sqrt(3))-sp.Rational(5,48))
    finite=sp.Rational(1,288)-symmetric_J
    equal("exact_symmetric_finite_mixed_coefficient",finite,
          sp.Rational(31,288)-imaginary_dilog/(9*sp.sqrt(3)))
    equal("minimal_subtraction_Gamma_constant",sp.limit(sp.exp(2*sp.EulerGamma*e)*sp.gamma(2*e)-1/(2*e),e,0),0)

    # Independent numerical quadratures verify the exact reductions.
    # Numerical residual bounds are certificate checks, not physical
    # replacements for the exact dilogarithm result.
    mp.mp.dps=75
    D,Z=mp.mpf(3),mp.mpf(1)
    def integrated_v(bb):
        if bb==0:return mp.mpf(0)
        cc=Z*(1-bb)/bb
        if cc==0:return mp.log(D)
        return (1-bb)*((D+cc)*mp.log(D+cc)-D*mp.log(D)-cc)/cc
    numerical_bv=mp.quad(integrated_v,[0,mp.mpf("0.5"),1])
    exact_bv=(D*mp.log(D)-Z*mp.log(Z))/(2*(D-Z))
    assert abs(numerical_bv-exact_bv)<mp.mpf("1e-65")
    checks["independent_reduced_b_v_quadrature_65_digits"]=True
    def last_integrand(tt):
        value=tt*(1-tt)
        if not value:return -mp.mpf(5)/18
        den=1-value
        return (1-den**(-3))*mp.log(value)/6-mp.mpf(1)/36-1/(12*den)-1/(6*den**2)
    numerical_J=mp.quad(last_integrand,[0,mp.mpf("0.5"),1])/4
    dilog=mp.im(mp.polylog(2,mp.e**(mp.j*mp.pi/3)))
    exact_J=dilog/(9*mp.sqrt(3))-mp.mpf(5)/48
    assert abs(numerical_J-exact_J)<mp.mpf("1e-65")
    checks["independent_symmetric_one_dimensional_quadrature_65_digits"]=True
    return {"schema":"stage30-independent-open-Q2-outer-mixed-integral-v1",
            "input":"Original inner ordered kernel -2 Gamma(1+epsilon)/(16*pi^2) integral da db a[(1-a)p^2+b p.q] Delta^(-1-epsilon) S_MNR qhat_R, sewn with qhat_T/[q^2(q-r)^2]; external hat(p)=hat(r)=0 are the specified kinematics",
            "all_epsilon_outer_delta_hat_coefficient":"-exp(2 EulerGamma epsilon)*mu^(4epsilon)*Gamma(2epsilon)/(16*pi^2)^2 times integral_0^1 db integral_0^1 dt integral_{y,z>=0,y+z<=1} dy dz [b(1-b)]^(-epsilon) z^epsilon (1-b)t/b * [(1-(1-b)t-bzt)p^2+b y p.r] D^(-2epsilon)",
            "continued_parameter_denominator":"D=y(1-y)r^2+z(1-z)t^2 p^2+2yzt p.r+zt(1-t)p^2/b",
            "open_tensor_boundary":"The outer Gaussian gives delta_hat_RT/2 before multiplication by the original inner factor. It does not trace the two open hatted indices into -2epsilon.",
            "explicit_mixed_parameter_weight":"(1-b)t y [b(1-b)]^(-epsilon) z^epsilon D^(-2epsilon)",
            "convergent_mixed_zero_order":"1/24",
            "mixed_finite_before_overall_minus":"1/288-J, with J=integral db dt dy dz (1-b)t y log(D/mu^2)",
            "exact_two_dimensional_logarithmic_integral":"J=integral_0^1 dy integral_0^(1-y) dw y(1-y-w)/[2(1-y)]*[log(Delta/mu^2)+Z/(Delta-Z)log(Delta/Z)], Delta=w(1-w)p^2+y(1-y)r^2+2wy p.r, Z=w(1-y-w)p^2/(1-y)",
            "symmetric_kinematics":"p^2=r^2=(p+r)^2=s>0; p.r=-s/2; all external massless denominators remain nonexceptional",
            "exact_symmetric_logarithmic_integral":"J=log(s/mu^2)/24+Im Li_2(exp(i*pi/3))/(9sqrt(3))-5/48",
            "symmetric_pole_and_finite_before_overall_minus":"1/(48epsilon)+31/288-Im Li_2(exp(i*pi/3))/(9sqrt(3))-log(s/mu^2)/24",
            "scope":"Only the coefficient of p.r after the outer Gaussian shift is evaluated through the finite term. The original b*p.q numerator also supplies a -b*z*t*p^2 term, which remains in the separate p^2 sector. The exact all-epsilon Gaussian representation of the entire supplied kernel is given. The p^2 sector, its overlapping proper-source forest, the remaining action-breaking terms and the full recovered physical Q2 form factor are not evaluated by this certificate.",
            "checks":checks,"check_count":len(checks),"all_pass":all(checks.values())}


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n";path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"independent outer mixed integral changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":report["all_pass"],"independent_checks":report["check_count"]}))


if __name__=="__main__":main()
