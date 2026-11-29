#!/usr/bin/env python3
"""Full continued two-loop source kernels with proper bulk Yukawa triangles.

The proper mixed barred/hatted triangle has zero strict local pole, but
its finite momentum-dependent tensor is integrated in the outer loop.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import chiral_primitive_integrals as P

s,e,h=P.s,P.e,P.h


def bar_hat_average(means,dots):
    A,B,C,D=means
    ab,ac,ad,bc,bd,cd=dots
    n=3-2*e
    denominator=n*(n-1)*(n+2)
    first,second,third=ab*cd,ac*bd,ad*bc
    aa=((n+1)*first-second-third)/denominator
    bb=((n+1)*second-first-third)/denominator
    cc=((n+1)*third-first-second)/denominator
    return (A*B*C*D*h*(1-h)+A*B*(1-h)*cd*(-2*e-h)/n
            +C*D*h*ab*(3+h)/n
            -h*(1-h)*(A*C*bd+A*D*bc+B*C*ad+B*D*ac)/n
            +aa*(3+h)*(-2*e-h)+(bb+cc)*h*(1-h))


def hat_bar_hat_squared_average(means,dots):
    A,B,C=means
    ab,ac,bc,cc=dots
    n=3-2*e
    denominator=n*(n-1)*(n+2)
    aa=((n+1)*ab*cc-2*ac*bc)/denominator
    bb=(n*ac*bc-ab*cc)/denominator
    return (A*B*C*C*h+A*B*cc*(-2*e-h)/n-ab*C*C*h/n
            -2*A*C*h*bc/n+2*B*C*(1-h)*ac/n
            -aa*(-2*e-h)-2*bb*(1-h))


def repeated_vertex():
    x,y,z,t,w=s.symbols('k2 kp2 ell2 ellp2 kell2')
    K=(y-x-1)/2
    L=(t-z-1)/2
    kk=x-K*K
    ll=z-L*L
    kl=(x+z-w)/2-K*L
    return (x,y,z,t,w),-bar_hat_average((K,L,K,L),(kl,kk,kl,kl,ll,kl))


def general_vertex(open_output=False):
    x,y,z,t,w=s.symbols('k2 kp2 r2 rp2 ell2')
    K=(y-x-1)/2
    L=(y-x-t+z)/2
    Q=L-K-1
    kk=x-K*K
    kl=(x+w-z)/2-K*L
    lq=(w-x+z)/2-L-L*Q
    kq=(w-x-z)/2-K-K*Q
    if open_output:
        return (x,y,z,t,w),hat_bar_hat_squared_average((L,Q,K),(lq,kl,kq,kk))
    return (x,y,z,t,w),-bar_hat_average((K,L,K,Q),(kl,kk,kq,kl,lq,kq))


def independent_repeated_bubble():
    # Direct mixed rank-two inner moment. Orthogonal barred/hatted
    # metric components give zero covariance term, not zero mean term.
    inner=s.gamma(1+e)*s.gamma(1-e)**2/(2*s.gamma(2-2*e))
    # The outer hat(k)^2 bar(k)^2 moment has two covariance, one
    # covariance, and zero covariance terms, all kept before expansion.
    outer=(-2*e*s.gamma(2*e)*s.gamma(3-e)*s.gamma(1-2*e)
           +(-e+(e+2)*h)*s.gamma(1+2*e)*s.gamma(2-e)*s.gamma(2-2*e)
           +h*(1-h)*s.gamma(2+2*e)*s.gamma(1-e)*s.gamma(3-2*e))
    outer/=s.gamma(3+e)*s.gamma(4-3*e)
    return -inner*outer


def certificate():
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    n,first,second,third=s.symbols('n first second third')
    denominator=n*(n-1)*(n+2)
    coefficients=[((n+1)*first-second-third)/denominator,
                  ((n+1)*second-first-third)/denominator,
                  ((n+1)*third-first-second)/denominator]
    for index,target in enumerate((first,second,third)):
        check('independent_rank_four_trace_'+str(index),
              s.factor(n*n*coefficients[index]+n*sum(coefficients[j] for j in range(3) if j!=index)-target)==0)
    expected={
        'classes_2_and_14':(1-h)**2/12,
        'class_3':(1+12*s.zeta(3)+(12*s.zeta(3)-9)*h)/60,
        'class_8':(-5+(7-36*s.zeta(3))*h+(12*s.zeta(3)-9)*h*h)/60,
    }
    results={}
    for name,average,indices in (
        ('classes_2_and_14',repeated_vertex,(2,1,2,0,1)),
        ('class_3',lambda:general_vertex(True),(2,1,1,1,1)),
        ('class_8',general_vertex,(2,1,1,1,1))):
        products,laurent,ledger=P.integrate_average(average,indices)
        for order in (-3,-2,-1):
            check(name+'_full_pole_'+str(order),s.factor(laurent.coeff(e,order))==0)
        check(name+'_finite_full_hat_kernel',s.factor(laurent-expected[name])==0)
        if name=='classes_2_and_14':
            independent=P.gamma_decomposition(independent_repeated_bubble())
            check('repeated_triangle_independent_two_bubble_Gamma_identity',
                  set(products)==set(independent) and all(s.factor(products[sig]-independent[sig])==0 for sig in products))
        results[name]={
            'starting_five_denominator_powers':indices,
            'all_epsilon_scalar':[
                {'Gamma_1_plus_multiple_epsilon_powers':[[str(c),str(power)] for c,power in signature],
                 'rational_coefficient':str(rational)}
                for signature,rational in products.items()],
            'finite_full_hat_coefficient':str(s.expand(expected[name])),
            'open_output_tensor':('original plus-source row * slashhat(p) * slashbar(p) / p^2'
                                  if name=='class_3' else 'original full plus-source row'),
            'scalar_integral_ledger':ledger,
        }
    check('repeated_bulk_triangle_is_not_erased_by_zero_proper_pole',expected['classes_2_and_14']!=0)
    return {'schema':'stage31-original-bulk-Yukawa-triangle-integrals-v1',
            'checks':checks,'check_count':len(checks),'all_checks_passed':True,
            'classes':results,
            'common_loop_factor':'exp(2 gamma_E epsilon) * (mu^2/p^2)^(2 epsilon) / (16 pi^2)^2',
            'hat_ratio_definition':'h=hat(p)^2/p^2, used only as a program variable',
            'original_dimension':'4-2 epsilon; barred metric trace 4; hatted metric trace -2 epsilon',
            'kinematics':'scalar(0), fermion(p), p^2>0; p is fully continued',
            'strict_proper_counterterms':'Each proper degree-zero Yukawa triangle has a mixed barred/hatted ultraviolet angular tensor, hence zero strict pole. The full finite triangle remains inside the two-loop integrations.',
            'overall_source_poles':'All full Laurent poles vanish in each displayed class.',
            'scope':'Four ordinary source classes in the Stage30 eighteen-class census. No physical Q2, actual classical-partner sum, general scalar momentum, or derivative-word completion is inferred.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    result=certificate()
    encoded=json.dumps(result,indent=2)+'\n'
    target=Path(__file__).with_suffix('.json')
    if args.check:
        assert target.read_text()==encoded,'Bulk-Yukawa-triangle integral certificate differs from exact regeneration'
    else:
        target.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'check_count':result['check_count'],
                      'finite_coefficients':{name:row['finite_full_hat_coefficient'] for name,row in result['classes'].items()}}),flush=True)


if __name__=='__main__':
    main()
