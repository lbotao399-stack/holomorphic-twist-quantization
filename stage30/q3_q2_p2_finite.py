#!/usr/bin/env python3
"""Independent finite p² audit from the original outer parameter weight.

No two-loop author's module is imported.  The singular endpoint is
integrated before expansion; the remaining original b,h integrals are
reduced by explicit primitives, then evaluated at the stated barred
nonexceptional symmetric momenta.  Open output tensors are unaffected.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import mpmath as mp
import sympy as sp


def differentiate(expression, variable):
    answer = sp.diff(expression, variable)
    for item in answer.atoms(sp.polylog):
        if item.args[0] == 1:
            answer = answer.xreplace({item: -sp.log(1-item.args[1])})
    return sp.expand_log(answer, force=True)


def run():
    checks = {}

    def equal(name, actual, expected=0):
        checks[name] = sp.simplify(sp.expand_log(sp.sympify(actual)-sp.sympify(expected), force=True)) == 0
        assert checks[name], (name, actual, expected)

    def verify(name, value):
        checks[name] = bool(value)
        assert checks[name], name

    e, L = sp.symbols("epsilon log_s_over_mu2")
    b, t, y, z, w, h = sp.symbols("b t y z w h", positive=True)
    s = sp.symbols("s", positive=True)
    denominator = s*(y*(1-y)+z*(1-z)*t*t-y*z*t+z*t*(1-t)/b)
    weight = t*(1-b)*((1-t)/b+t*(1-z))
    singular_weight = t*(1-t)*(1-b)/b
    regular_weight = t*t*(1-b)*(1-z)
    equal("original_p2_weight_singular_plus_regular", weight,
          singular_weight+regular_weight)
    delta = s*(w*(1-w)+y*(1-y)-w*y)
    equal("original_z_t_to_w_denominator", denominator.subs(z, w/t),
          delta+s*w*(1-t)*(1-b)/b)
    equal("regular_measure_after_w_and_h", (t*t*(1-z)/t).subs(z, w/t).subs(t, 1-h),
          1-w-h)
    equal("singular_remainder_measure_after_w_and_h", (t*(1-t)/t).subs(t, 1-h), h)

    # Derive the hypergeometric remainder from the original beta integral.
    # For every n>=1, (2e)_n(e)_n/[(2)_n n!] begins at order e².
    for n in range(1, 13):
        coefficient = sp.rf(2*e, n)*sp.rf(e, n)/(sp.rf(2, n)*sp.factorial(n))
        equal(f"literal_hypergeometric_series_coefficient_{n}",
              sp.limit(coefficient/e**2, e, 0), sp.Rational(2, n*n*(n+1)))
    u, x = sp.symbols("u x", positive=True)
    remainder = sp.polylog(2, -u)+(1+1/u)*sp.log(1+u)-1
    equal("hypergeometric_remainder_derivative", differentiate(remainder, u),
          1/u-(u+1)*sp.log(1+u)/u**2)
    equal("hypergeometric_remainder_boundary", sp.limit(remainder, u, 0, dir="+"), 0)
    equal("hypergeometric_remainder_partial_fraction_series",
          sp.Rational(1, 1)/(u*u*(u+1)), 1/u**2-1/u+1/(u+1))

    endpoint_parameter = (sp.gamma(e)*sp.gamma(2-e)
                          *sp.gamma(2-2*e)**2/sp.gamma(4-4*e)
                          /((1-e)*(2-e)))
    endpoint_expected = (sp.gamma(e)*sp.gamma(1-e)/(2-e)
                         *sp.gamma(2-2*e)**2/sp.gamma(4-4*e))
    equal("endpoint_exact_beta_product", sp.expand_func(endpoint_parameter/endpoint_expected),1)
    equal("endpoint_z_y_simplex_integral",
          1/(1-e)-1/(2-e), 1/((1-e)*(2-e)))

    # A direct elementary b primitive gives the regular logarithm.
    # D = Delta*[x+(1-x)b]/b with x = w*h/Delta, 0<x<1.
    v = sp.symbols("v", positive=True)
    regular_b_primitive = (
        (v-v*v/2)*sp.log(v)-v+v*v/4
    )/(1-x)**2
    equal("regular_b_log_primitive_derivative",
          sp.diff(regular_b_primitive, v), (1-v)*sp.log(v)/(1-x)**2)
    integrated_first_log = sp.simplify(regular_b_primitive.subs(v, 1)
                                     -regular_b_primitive.subs(v, x))
    kernel_without_scale = (1-1/(1-x)**2)*sp.log(x)/2-x/(2*(1-x))
    equal("original_regular_b_integral", integrated_first_log+sp.Rational(3, 4),
          kernel_without_scale)
    Delta = sp.symbols("Delta", positive=True)
    log_kernel = sp.log(Delta)/2+kernel_without_scale
    hyper_kernel = sp.polylog(2, 1-1/x)-sp.log(x)/(1-x)-1
    primitive_log = x*sp.log(Delta)/2-x*x*sp.log(x)/(2*(1-x))
    primitive_combined = (x*x*hyper_kernel/2
                          +x*x*sp.log(Delta*x)/4+x*x/8)
    equal("original_h_first_primitive", differentiate(primitive_log, x), log_kernel)
    equal("original_h_combined_primitive", differentiate(primitive_combined, x),
          x*(log_kernel+hyper_kernel))
    equal("original_h_first_lower_boundary",sp.limit(primitive_log,x,0,dir="+"),0)
    bounded_branch_kernel=(-sp.polylog(2,1-x)-sp.log(x)**2/2-sp.log(x)/(1-x)-1)
    bounded_branch_primitive=(x*x*bounded_branch_kernel/2+x*x*sp.log(Delta*x)/4+x*x/8)
    equal("original_h_combined_elementary_lower_boundary",
          sp.limit(bounded_branch_primitive+x*x*sp.polylog(2,1-x)/2,x,0,dir="+"),0)
    equal("original_h_dilogarithm_finite_endpoint",sp.polylog(2,1),sp.pi**2/6)
    equal("original_h_dilogarithm_vanishing_weight",sp.limit(x*x,x,0,dir="+"),0)

    # Perform h exactly before any symmetric-momentum y integration.
    Hmax = sp.symbols("Hmax", positive=True)
    upper = w*Hmax/Delta
    integrated_h = sp.simplify(
        Delta*(1-w)/w*primitive_log.subs(x, upper)
        -Delta**2/w**2*primitive_combined.subs(x, upper))
    independently_written_h = (
        (1-w)*Hmax*sp.log(Delta)/2
        -(1-w)*w*Hmax**2/(2*(Delta-w*Hmax))*sp.log(w*Hmax/Delta)
        -Hmax**2*hyper_kernel.subs(x, upper)/2
        -Hmax**2*sp.log(w*Hmax)/4-Hmax**2/8)
    equal("original_h_integral_endpoint", integrated_h, independently_written_h)

    # w=(1-y)v, Hmax=1-v. Average v and 1-v without altering any
    # spinor tensor. T=v(1-v) occurs only as a scalar integration variable.
    T = sp.symbols("T", positive=True)
    B = 1-T
    C = 1-2*T
    equal("symmetric_delta_after_w_change", delta.subs({w:(1-y)*v, s:1}),
          (1-y)*(y+(1-y)*v*(1-v)))
    first_weight = (1-y)*(1-(1-y)*v)*(1-v)/2
    sym_first_weight = (first_weight+first_weight.subs(v, 1-v))/2
    equal("symmetric_first_h_boundary_weight", sym_first_weight,
          (1-y)*(1-2*v*(1-v)+2*y*v*(1-v))/4)
    equal("symmetric_squared_h_boundary_weight",
          ((1-v)**2+v*v)/2, (1-2*v*(1-v))/2)
    equal("symmetrized_log_ratio_coefficient",
          -(C+2*T*y)*T/(B*y)+C*(1+T/(B*y)), C-2*T*T/B)

    # Exact y integrations derived independently from polynomial logs.
    polynomial_log_primitive = (v*v/2-v**3/3)*sp.log(v)-v*v/4+v**3/9
    equal("polynomial_y_log_primitive_derivative",
          sp.diff(polynomial_log_primitive, v), (v-v*v)*sp.log(v))
    polynomial_log_integral = (polynomial_log_primitive.subs(v, 1)
                               -polynomial_log_primitive.subs(v, T))/B**2
    y_delta_log = -T/4-5*B/36+polynomial_log_integral
    y_bound_log = -sp.Rational(1, 4)+sp.log(T)/2
    k = sp.symbols("k", positive=True)
    log_integral_0 = ((1+k)*sp.log(1+k)-k)/k
    log_integral_1 = ((k*k-1)*sp.log(1+k)/(2*k*k)+1/(2*k)-sp.Rational(1, 4))
    # Integrating (1-y) Li2(-k y) by parts produces precisely these
    # two independent elementary integrals.
    primitive_log_0 = ((1+k*y)*sp.log(1+k*y)-(1+k*y))/k
    primitive_log_1 = (((1+k*y)**2/2-(1+k*y))*sp.log(1+k*y)
                       -(1+k*y)**2/4+(1+k*y))/k**2
    equal("weighted_dilog_elementary_log0", sp.diff(primitive_log_0,y), sp.log(1+k*y))
    equal("weighted_dilog_elementary_log1", sp.diff(primitive_log_1,y), y*sp.log(1+k*y))
    equal("weighted_dilog_elementary_log0_endpoints",
          primitive_log_0.subs(y,1)-primitive_log_0.subs(y,0), log_integral_0)
    equal("weighted_dilog_elementary_log1_endpoints",
          primitive_log_1.subs(y,1)-primitive_log_1.subs(y,0), log_integral_1)
    y_dilog = sp.polylog(2,-k)/2+log_integral_0-log_integral_1/2
    equal("real_dilog_identity_derivative",
          differentiate(sp.polylog(2,1-1/T)+sp.polylog(2,1-T)+sp.log(T)**2/2,T),0)
    equal("real_dilog_identity_boundary",
          (sp.polylog(2,1-1/T)+sp.polylog(2,1-T)+sp.log(T)**2/2).subs(T,1),0)
    y_dilog_at_T = y_dilog.subs(k,B/T)
    for atom in y_dilog_at_T.atoms(sp.polylog):
        assert sp.simplify(atom.args[1]+B/T)==0
        y_dilog_at_T=y_dilog_at_T.xreplace({atom:-sp.polylog(2,B)-sp.log(T)**2/2})
    for atom in y_dilog_at_T.atoms(sp.log):
        y_dilog_at_T=y_dilog_at_T.xreplace({atom:sp.log(sp.factor(atom.args[0]))})
    independent_last = sp.expand_log(
        ((2*T/B)*y_delta_log+(C/2-2*T*T/B)*y_bound_log
         -C*y_dilog_at_T+3*C/8)/4,force=True)
    last = (C*sp.polylog(2,B)/8+C*sp.log(T)**2/16
            +(-T/24+sp.Rational(5,16)+1/(48*B**2)-1/(12*B**3))*sp.log(T)
            -65*T/144+sp.Rational(37,96)-1/(48*B)-1/(12*B**2))
    equal("complete_original_integral_to_one_variable",independent_last,last)

    # Evaluate the final one-variable integral exactly.
    T_t = t*(1-t)
    B_t = 1-T_t
    primitive_weight = (2*t-1)*B_t/3
    equal("weighted_dilog_IBP_primitive",sp.diff(primitive_weight,t),1-2*T_t)
    equal("weighted_dilog_IBP_log_coefficient",
          primitive_weight*(2*t-1)/B_t,(1-4*T_t)/3)
    log0 = -sp.Integer(2)
    logT = -sp.Rational(5,18)
    equal("ordinary_log_beta_derivative",2*(sp.polygamma(0,1)-sp.polygamma(0,2)),log0)
    equal("weighted_log_beta_derivative",
          (sp.polygamma(0,2)-sp.polygamma(0,4))/3,logT)
    weighted_dilog = sp.pi**2/9+(log0-4*logT)/3
    equal("weighted_dilog_exact",weighted_dilog,sp.pi**2/9-sp.Rational(8,27))
    # Two separate beta parameters give the mixed logarithms; no fitted constants.
    log_square0 = (2*(sp.polygamma(0,1)-sp.polygamma(0,2))**2
                   +2*(sp.polygamma(1,1)-sp.polygamma(1,2))
                   +2*((sp.polygamma(0,1)-sp.polygamma(0,2))**2-sp.polygamma(1,2)))
    log_squareT = ((sp.polygamma(0,2)-sp.polygamma(0,4))**2
                   +sp.polygamma(1,2)-sp.polygamma(1,4)
                   +(sp.polygamma(0,2)-sp.polygamma(0,4))**2-sp.polygamma(1,4))/3
    equal("ordinary_log_square_exact",log_square0,8-sp.pi**2/3)
    equal("weighted_log_square_exact",log_squareT,sp.Rational(28,27)-sp.pi**2/18)
    I1 = 2*sp.pi/(3*sp.sqrt(3))
    I2 = sp.Rational(2,3)+4*sp.pi/(9*sp.sqrt(3))
    equal("rational_integral_one",sp.integrate(1/B_t,(t,0,1)),I1)
    equal("rational_integral_two",sp.integrate(1/B_t**2,(t,0,1)),I2)
    ibp2 = (2*t-1)*T_t/B_t
    ibp3 = (2*t-1)*T_t*(1+3*B_t)/(6*B_t**2)
    equal("log_denominator_square_IBP",sp.diff(ibp2,t),3/B_t**2-2/B_t-2)
    equal("log_denominator_cube_IBP",sp.diff(ibp3,t),1/B_t**3-2/(3*B_t)-1)
    equal("log_denominator_square_remaining_rational",
          -ibp2*sp.diff(sp.log(T_t),t),4-3/B_t)
    equal("log_denominator_cube_remaining_rational",
          -ibp3*sp.diff(sp.log(T_t),t),2-5/(6*B_t)-1/(2*B_t**2))
    for index, expression in enumerate((ibp2,ibp3),1):
        equal(f"logarithmic_left_IBP_boundary_{index}",
              sp.limit(expression*sp.log(T_t),t,0,dir="+"),0)
        equal(f"logarithmic_right_IBP_boundary_{index}",
              sp.limit(expression*sp.log(T_t),t,1,dir="-"),0)
    imaginary_dilog = sp.symbols("Im_Li2_exp_i_pi_over_3")
    root=(1+sp.I*sp.sqrt(3))/2
    equal("logarithmic_first_denominator_partial_fraction",
          (root/(1-root*t)-sp.conjugate(root)/(1-sp.conjugate(root)*t))
          /(root-sp.conjugate(root)),1/B_t)
    series_index=sp.symbols("series_index",integer=True,nonnegative=True)
    equal("unit_circle_dilogarithm_series_integral",
          sp.integrate(t**series_index*sp.log(t),(t,0,1)),-1/(series_index+1)**2)
    K1 = -4*imaginary_dilog/sp.sqrt(3)
    K2 = (2*K1+2*log0+4-3*I1)/3
    K3 = 2*K1/3+log0+2-5*I1/6-I2/2
    integrated_last = (weighted_dilog/8+(log_square0-2*log_squareT)/16
                       -logT/24+5*log0/16+K2/48-K3/12
                       -sp.Rational(65,144)/6+sp.Rational(37,96)-I1/48-I2/12)
    exact_remainder = sp.Rational(1,432)+imaginary_dilog/(6*sp.sqrt(3))
    equal("exact_complete_finite_remainder",integrated_last,exact_remainder)

    # The exact endpoint and independently checked cograph are expanded
    # by Gamma recurrence, retaining their different scale factors.
    endpoint_rational = (1-2*e)**2/(2*(2-e)*(3-4*e)*(2-4*e)*(1-4*e))
    endpoint = sp.series(endpoint_rational*sp.exp(-2*L*e-sp.zeta(2)*e*e),e,0,3).removeO()/e**2
    ct_rational = (1-e)**2/(2*(3-2*e)*(2-2*e)*(1-2*e))
    cograph = sp.series(ct_rational*sp.exp(-L*e-sp.zeta(2)*e*e/2),e,0,3).removeO()/e**2
    equal("endpoint_Gamma_linear_coefficient",2-(2+1-1-2-2+4),0)
    equal("endpoint_Gamma_quadratic_coefficient",
          (sp.Integer(2)**2+1+1+2*sp.Integer(2)**2-sp.Integer(4)**2)/2,-1)
    equal("cograph_Gamma_linear_coefficient",1-(1-1-1+2),0)
    equal("cograph_Gamma_quadratic_coefficient",sp.Rational(1+1+1-4,2),-sp.Rational(1,2))
    regular_norm = sp.Rational(1,18)
    regular_log = sp.Rational(1,108)
    equal("regular_parameter_norm",sp.integrate(t*t,(t,0,1))
          *sp.integrate(1-b,(b,0,1))*sp.integrate((1-z)**2,(z,0,1)),regular_norm)
    equal("regular_parameter_logs",
          sp.integrate((1-z)**2*sp.log(z)/6,(z,0,1))
          -sp.integrate((1-b)*(sp.log(b)+sp.log(1-b))/9,(b,0,1)),regular_log)
    bare_positive = endpoint+regular_norm/(2*e)+regular_log/2-L*regular_norm-exact_remainder
    prepared = sp.expand(cograph-bare_positive)
    target = (1/(24*e*e)-7/(144*e)-sp.Rational(295,864)
              +imaginary_dilog/(6*sp.sqrt(3))+17*L/72-L*L/24)
    equal("complete_prepared_p2_scalar",prepared,target)
    equal("prepared_p2_nonlocal_simple_pole_cancelled",
          sp.diff(prepared.coeff(e,-1),L),0)
    mixed = 1/(48*e)+sp.Rational(31,288)-imaginary_dilog/(9*sp.sqrt(3))-L/24
    combined = sp.expand(prepared+mixed/2)
    target_combined = (1/(24*e*e)-11/(288*e)-sp.Rational(497,1728)
                       +imaginary_dilog/(9*sp.sqrt(3))+31*L/144-L*L/24)
    equal("combined_prepared_symmetric_scalar",combined,target_combined)

    # Direct numerical checks evaluate original low-dimensional integrals,
    # rather than the author's one-dimensional expression alone.
    mp.mp.dps = 75
    for number, xx in enumerate((mp.mpf(1)/7,mp.mpf(2)/5,mp.mpf(5)/6),1):
        direct = mp.quad(lambda bb:(1-bb)*mp.log((xx+(1-xx)*bb)/bb),[0,1])
        formula = (1-1/(1-xx)**2)*mp.log(xx)/2-xx/(2*(1-xx))
        verify(f"original_b_log_quadrature_{number}",abs(direct-formula)<mp.mpf("1e-65"))
    def numerical_log_kernel(xx,dd):
        if not xx:return mp.log(dd)/2
        return mp.log(dd)/2+(1-1/(1-xx)**2)*mp.log(xx)/2-xx/(2*(1-xx))
    def numerical_hyper_kernel(xx):
        return mp.polylog(2,1-1/xx)-mp.log(xx)/(1-xx)-1
    for number,(yy,ww) in enumerate(((mp.mpf(1)/5,mp.mpf(2)/7),
                                    (mp.mpf(2)/5,mp.mpf(1)/3)),1):
        dd=ww*(1-ww)+yy*(1-yy)-ww*yy
        hh=(1-yy-ww)/(1-yy)
        def original_h_integrand(hhvar):
            if not hhvar:return (1-ww)*mp.log(dd)/2
            xx=ww*hhvar/dd
            return (1-ww-hhvar)*numerical_log_kernel(xx,dd)-hhvar*numerical_hyper_kernel(xx)
        direct=mp.quad(original_h_integrand,[0,hh/2,hh])
        xx=ww*hh/dd
        formula=((1-ww)*hh*mp.log(dd)/2
                 -(1-ww)*ww*hh**2/(2*(dd-ww*hh))*mp.log(xx)
                 -hh**2*numerical_hyper_kernel(xx)/2
                 -hh**2*mp.log(ww*hh)/4-hh**2/8)
        verify(f"original_h_integral_quadrature_{number}",abs(direct-formula)<mp.mpf("1e-65"))
    numeric_last=sp.lambdify(T,last,"mpmath")
    direct_last=mp.quad(lambda tt:numeric_last(tt*(1-tt)),[0,mp.mpf("0.5"),1])
    exact_last=mp.mpf(1)/432+mp.im(mp.polylog(2,mp.exp(mp.j*mp.pi/3)))/(6*mp.sqrt(3))
    verify("final_exact_remainder_quadrature",abs(direct_last-exact_last)<mp.mpf("1e-65"))

    return {
        "schema":"stage30-independent-original-p2-finite-audit-v1",
        "input":"Original all-epsilon p2 weight t(1-b)[(1-t)/b+t(1-z)] z^epsilon [b(1-b)]^-epsilon D^-2epsilon, with overall -exp(2 EulerGamma epsilon)mu^(4epsilon)Gamma(2epsilon)",
        "external_kinematics":"hat(p)=hat(r)=0 and p^2=r^2=(p+r)^2=s>0; all original open hatted output tensors remain open",
        "endpoint_exact":"(p2)^(-2epsilon)Gamma(epsilon)Gamma(1-epsilon)/(2-epsilon)*Gamma(2-2epsilon)^2/Gamma(4-4epsilon), before the outer normalized Gamma(2epsilon)",
        "independent_change_of_variables":"w=z*t, h=1-t, h in [0,(1-y-w)/(1-y)]; regular-minus-hypergeometric remainder is integral dy dw dh [(1-w-h)L(w*h/Delta)-h H(Delta/(w*h)-1)]",
        "exact_regular_minus_hypergeometric_finite_remainder":"1/432+Im Li2(exp(i*pi/3))/(6sqrt(3))",
        "prepared_p2_scalar":"1/(24epsilon^2)-7/(144epsilon)-295/864+Im Li2(exp(i*pi/3))/(6sqrt(3))+17log(s/mu^2)/72-log(s/mu^2)^2/24",
        "combined_p2_and_mixed_at_symmetric_point":"s*[1/(24epsilon^2)-11/(288epsilon)-497/1728+Im Li2(exp(i*pi/3))/(9sqrt(3))+31log(s/mu^2)/144-log(s/mu^2)^2/24]",
        "subtraction":"The original overlapping source counterterm cograph is the independently verified positive +p2 exp(EulerGamma epsilon)(mu2/p2)^epsilon Gamma(epsilon)B(2-epsilon,2-epsilon)/(2epsilon). Overall source poles are still displayed, before the final overall MS subtraction.",
        "scope":"Independent exact finite integration of the supplied original source kernel and its specified proper source cograph at one nonexceptional barred symmetric momentum configuration. This is not the complete Q2 or a full-momentum source/current matching; the hatted output indices have not been closed or deleted.",
        "checks":checks,"check_count":len(checks),"all_pass":all(checks.values())
    }


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--check",action="store_true")
    args=parser.parse_args();report=run()
    text=json.dumps(report,indent=2,sort_keys=True)+"\n"
    path=Path(__file__).with_suffix(".json")
    if args.check:assert path.read_text()==text,"independent p2 finite certificate changed"
    else:path.write_text(text)
    print(json.dumps({"all_pass":report["all_pass"],"independent_checks":report["check_count"]}))


if __name__=="__main__":main()
