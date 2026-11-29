#!/usr/bin/env python3
"""Exact original primitive two-loop BMHV source integrals.

The five denominators are k^2,(k+p)^2,r^2,(r+p)^2,(k-r)^2.
No four-dimensional numerator is substituted inside an inner loop.
All barred/hatted metric traces are retained at D=4-2 epsilon.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s
from functools import lru_cache
from math import factorial
e,h=s.symbols('epsilon h');H=2-e;D=4-2*e

def G(a,b):
 a,b=s.sympify(a),s.sympify(b)
 if a.is_integer and a.is_nonpositive or b.is_integer and b.is_nonpositive:return s.Integer(0)
 return s.gamma(a+b-H)*s.gamma(H-a)*s.gamma(H-b)/(s.gamma(a)*s.gamma(b)*s.gamma(2*H-a-b))

def boundary(t):
 # Gaussian integration of the missing-line numerator, followed by
 # a massless bubble. n=0 is the usual iterated-bubble formula.
 a,b,c,d,f=map(s.Integer,t)
 if f<=0 and min(a,b,c,d)<=0:return s.Integer(0)
 if f<=0:
  n=int(-f);out=0
  for j in range(n+1):
   # integrate k with numerator (k-r)^(2n), denominator k^(2a)(k+p)^(2b)
   base=s.binomial(n,j)*s.rf(H+n-j,j)*s.gamma(a+b-H-j)/(s.gamma(a)*s.gamma(b))
   for u in range(n-j+1):
    for v in range(n-j-u+1):
     w=n-j-u-v
     out+=base*s.factorial(n-j)/(s.factorial(u)*s.factorial(v)*s.factorial(w))*(-1)**w*s.gamma(H+j-a+v+w)*s.gamma(H+j-b+u+w)/s.gamma(2*H+2*j-a-b+u+v+2*w)*G(c-u,d-v)
  return out
 if min(a,b,c,d)>=1:raise ValueError(t)
 # ensure missing first denominator a, using k/r and external-end symmetries
 if a>0:
  if b<=0:a,b,c,d=b,a,d,c
  elif c<=0:a,b,c,d=c,d,a,b
  else:a,b,c,d=d,c,b,a
 if b<=0:return s.Integer(0)
 n=int(-a);out=0
 for j in range(n+1):
  base=s.binomial(n,j)*s.rf(H+n-j,j)*s.gamma(b+f-H-j)/(s.gamma(b)*s.gamma(f))
  for u in range(n-j+1):
   for v in range(n-j-u+1):
    w=n-j-u-v
    out+=base*s.factorial(n-j)/(s.factorial(u)*s.factorial(v)*s.factorial(w))*(-1)**w*s.gamma(H+j-b+u+w)*s.gamma(H+j-f+v+w)/s.gamma(2*H+2*j-b-f+u+v+2*w)*G(c-u,d+b+f-H-j-w)
 return out

@lru_cache(None)
def I(t):
 # Integrate the exact total derivative d/dk dot (k-r). Each term
 # lowers c+d+f, so this recurrence terminates at an evaluated boundary.
 if min(t)<=0:return boundary(t)
 a,b,c,d,f=t
 return (a*I((a+1,b,c,d,f-1))+b*I((a,b+1,c,d,f-1))-a*I((a+1,b,c-1,d,f))-b*I((a,b+1,c,d-1,f)))/(D-a-b-2*f)

def gamma_decomposition(expr):
 # Normalize every Gamma(n+c epsilon) to Gamma(1+c epsilon).
 # factor_terms is essential: expanding a rational denominator can
 # hide a common Gamma factor inside an Add.
 expr=s.expand(expr)
 total={}
 for term in s.Add.make_args(expr):
  term=s.factor_terms(term)
  rat=term;signature={}
  for atom in term.atoms(s.gamma):
   arg=s.expand(atom.args[0]);n=arg.subs(e,0);coef=arg.coeff(e)
   assert n.is_integer,(atom,n)
   n=int(n)
   if coef==0:
    assert n>0,(atom,expr)
    rat=rat.subs(atom,s.factorial(n-1));continue
   power=term.as_powers_dict()[atom]
   assert power.is_integer
   signature[coef]=signature.get(coef,0)+power
   rf=s.prod(e*coef+r for r in range(1,n)) if n>=1 else 1/s.prod(e*coef-r for r in range(0,1-n))
   rat=rat.subs(atom,rf)
  sig=tuple(sorted((c,p) for c,p in signature.items() if p))
  total[sig]=total.get(sig,0)+rat
 return {sig:s.cancel(rat) for sig,rat in total.items() if rat!=0}

def series_from_signature(sig,rat):
 # The e^(2 gamma_E epsilon) loop measure cancels the linear Euler
 # constant in each two-loop normalized Gamma product.
 rat=s.cancel(rat)
 if rat==0:return 0
 series=s.series(rat,e,0,1).removeO().expand()
 low=min(t.as_powers_dict().get(e,0) for t in s.Add.make_args(series))
 assert sum(c*p for c,p in sig)==2,(sig,rat)
 if low>=0:return series
 log=sum(sum(p*(-1)**n*c**n for c,p in sig)*s.zeta(n)*e**n/n for n in range(2,int(-low)+1))
 gg=s.series(s.exp(log),e,0,int(-low)+1).removeO()
 return s.series(series*gg,e,0,1).removeO().expand()

def scalar_source_average():
 x,y,z,t,w=s.symbols('k2 kp2 r2 rp2 l2')
 K=(y-x-1)/2;L=(y-x-t+z)/2;Q=L-K-1
 kl=(x+w-z)/2-K*L;ll=w-L**2
 lq=(w-x+z)/2-L-L*Q;kq=(w-x-z)/2-K-K*Q
 n=3-2*e
 aa=(n*kl*lq-kq*ll)/(n*(n-1)*(n+2))
 cc=((n+1)*kq*ll-2*kl*lq)/(n*(n-1)*(n+2))
 out=(K*L**2*Q*h*(1-h)+K*L*(1-h)*lq*(-2*e-h)/n
      +L*Q*h*kl*(3+h)/n-h*(1-h)*(K*L*lq+K*Q*ll+L**2*kq+L*Q*kl)/n
      +aa*(3+h)*(-2*e-h)+(aa+cc)*h*(1-h))
 return (x,y,z,t,w),-out


def open_source_average():
 x,y,z,t,w=s.symbols('k2 kp2 r2 rp2 l2')
 K=(y-x-1)/2;L=(y-x-t+z)/2;Q=L-K-1
 kl=(x+w-z)/2-K*L;ll=w-L**2
 lq=(w-x+z)/2-L-L*Q;kq=(w-x-z)/2-K-K*Q
 n=3-2*e
 aa=((n+1)*kq*ll-2*kl*lq)/(n*(n-1)*(n+2))
 bb=(n*kl*lq-kq*ll)/(n*(n-1)*(n+2))
 out=(K*Q*L**2*h+K*Q*ll*(-2*e-h)/n-kq*L**2*h/n-2*K*L*h*lq/n
      +2*Q*L*(1-h)*kl/n-aa*(-2*e-h)-2*bb*(1-h))
 return (x,y,z,t,w),out


def auxiliary_source_average():
 x,y,z,t,w=s.symbols('k2 kp2 ell2 ellp2 kell2')
 K=(y-x-1)/2
 L=(t-z-1)/2
 dot=(x+z-w)/2
 return (x,y,z,t,w),-(K*L*h+(-2*e-h)*(dot-K*L)/(3-2*e))


def exchanged_scalar_source_average():
 x,y,z,t,w=s.symbols('k2 kp2 ell2 ellp2 kell2')
 K=(y-x-1)/2
 L=(t-z-1)/2
 M=L+1
 N=L-K
 kl=(x+z-w)/2-K*L
 ll=z-L**2
 kk=x-K**2
 ln=ll-kl
 kn=kl-kk
 n=3-2*e
 aa=(n*kl*ln-kn*ll)/(n*(n-1)*(n+2))
 cc=((n+1)*kn*ll-2*kl*ln)/(n*(n-1)*(n+2))
 out=(K*L*M*N*h*(1-h)+K*L*(1-h)*ln*(-2*e-h)/n
      +M*N*h*kl*(3+h)/n
      -h*(1-h)*(K*M*ln+K*N*ll+L*M*kn+L*N*kl)/n
      +aa*(3+h)*(-2*e-h)+(aa+cc)*h*(1-h))
 return (x,y,z,t,w),-out


def integrate_average(average,starting_indices=(1,1,1,1,2)):
 variables,numerator=average()
 polynomial=s.Poly(numerator,*variables)
 combined={};ledger=[]
 for powers,coefficient in polynomial.terms():
  indices=tuple(a-b for a,b in zip(starting_indices,powers))
  terms=gamma_decomposition(I(indices))
  for signature,rational in terms.items():
   combined[signature]=combined.get(signature,0)+coefficient*rational
  ledger.append({"indices":indices,"angular_coefficient":str(s.factor(coefficient)),
                 "normalized_Gamma_products":len(terms)})
 combined={signature:s.factor(s.cancel(rational)) for signature,rational in combined.items()}
 laurent=s.expand(sum(series_from_signature(signature,rational)
                      for signature,rational in combined.items()))
 return combined,laurent,ledger


def exact_partner():
 # The first vector bubble is evaluated before the hatted external
 # momentum of that subgraph is integrated in the second loop.
 inner=s.gamma(1+e)*s.gamma(1-e)**2/s.gamma(2-2*e)
 outer=(-e*s.gamma(2*e)*s.gamma(1-2*e)*s.gamma(2-e)
        +h*s.gamma(1+2*e)*s.gamma(2-2*e)*s.gamma(1-e))
 outer/=s.gamma(3-3*e)*s.gamma(2+e)
 return -inner*outer


def certificate():
 checks={}
 def check(name,value):
  checks[name]=bool(value)
  assert value,name
 # Independent tensor contractions determine the complete rotational
 # rank-four average. This is an identity in the continued dimension.
 n,first,third=s.symbols('n first third')
 first_coefficient=(n*first-third)/(n*(n-1)*(n+2))
 third_coefficient=((n+1)*third-2*first)/(n*(n-1)*(n+2))
 check('first_and_second_rank_four_traces',s.factor(n*(n+1)*first_coefficient+n*third_coefficient-first)==0)
 check('third_rank_four_trace',s.factor(2*n*first_coefficient+n*n*third_coefficient-third)==0)
 results={}
 expected={
  'scalar_source':s.Rational(1,6)+(s.zeta(3)/5-s.Rational(2,5))*h+(s.Rational(11,20)-2*s.zeta(3)/5)*h*h,
  'open_source':s.zeta(3)/10-s.Rational(3,40)+(s.Rational(11,20)-2*s.zeta(3)/5)*h,
  'auxiliary_source':s.Rational(1,4)+(s.Rational(1,6)-2*s.zeta(3))*h,
  'exchanged_scalar_source':s.Rational(1,6)+(s.Rational(3,40)-s.zeta(3)/10)*h
                            +(s.Rational(47,120)-3*s.zeta(3)/10)*h*h,
 }
 for name,average,indices in [('scalar_source',scalar_source_average,(1,1,1,1,2)),
                              ('open_source',open_source_average,(1,1,1,1,2)),
                              ('auxiliary_source',auxiliary_source_average,(1,1,1,1,1)),
                              ('exchanged_scalar_source',exchanged_scalar_source_average,(1,1,1,1,2))]:
  gamma,laurent,ledger=integrate_average(average,indices)
  for order in (-3,-2,-1):
   check(name+'_full_pole_'+str(order),s.factor(laurent.coeff(e,order))==0)
  check(name+'_complete_finite_hat_polynomial',s.factor(laurent-expected[name])==0)
  check(name+'_only_two_normalized_Gamma_products',len(gamma)==2)
  results[name]={
   'all_epsilon_scalar':[
    {'Gamma_1_plus_multiple_epsilon_powers':[[str(c),str(power)] for c,power in signature],
     'rational_coefficient':str(rational),
     'rational_coefficients_by_hat_ratio_power':{str(power):str(s.factor(s.expand(rational).coeff(h,power)))
                                               for power in range(3)}}
    for signature,rational in gamma.items()],
   'common_loop_factor':'exp(2 gamma_E epsilon) * (mu^2/p^2)^(2 epsilon) / (16 pi^2)^2',
   'finite_full_hat_coefficient':str(expected[name]),
   'momentum_assignment':'scalar(p),fermion(0)' if name=='exchanged_scalar_source' else 'scalar(0),fermion(p)',
   'source_output_tensor':'original full plus-source row' if name!='open_source'
                          else 'original full plus-source row * slashhat(p) * slashbar(p) / p^2',
   'scalar_integral_ledger':ledger,
  }
 check('finite_exchanged_routing_difference',
       s.factor(expected['exchanged_scalar_source']-expected['scalar_source']
                -(19-12*s.zeta(3))*h*(3-h)/120)==0)
 partner=gamma_decomposition(exact_partner())
 partner_laurent=s.expand(sum(series_from_signature(signature,rational) for signature,rational in partner.items()))
 check('partner_full_finite_kernel',s.factor(partner_laurent-s.Rational(1,4)+h/2)==0)
 expected_partner=((1-e)-2*(1-2*e)*h)/(2*(1+e)*(1-2*e)*(1-3*e)*(2-3*e))
 check('partner_exact_normalized_Gamma_quotient',len(partner)==1 and
       s.factor(next(iter(partner.values()))-expected_partner)==0)
 # Independent local residue: Schwinger parameters in the primitive
 # ordinary graph give exactly this absolutely convergent projective
 # period. Neither a four-dimensional inner subgraph nor its limit is used.
 a,b=s.symbols('a b',positive=True)
 inner=a**2*s.integrate(b/(a+(a+1)*b)**4,(b,0,s.oo))
 period=s.integrate(inner,(a,0,s.oo))
 check('independent_Schwinger_local_period',period==s.Rational(1,6))
 partner_inner=a*s.integrate(b/(a+(a+1)*b)**3,(b,0,s.oo))
 partner_period=s.integrate(partner_inner,(a,0,s.oo))/2
 check('independent_partner_Schwinger_local_period',partner_period==s.Rational(1,4))
 check('independent_auxiliary_Schwinger_local_period',partner_period==expected['auxiliary_source'].subs(h,0))
 master=gamma_decomposition(I((1,1,1,1,1)))
 master_laurent=s.expand(sum(series_from_signature(signature,rational) for signature,rational in master.items()))
 check('independent_five_propagator_master',s.factor(master_laurent-6*s.zeta(3))==0)
 return {'schema':'stage31-primitive-chiral-two-loop-integrals-v1',
         'checks':checks,'check_count':len(checks),'all_checks_passed':True,
         'momentum_scope':'Three primitive ordinary classes are evaluated at scalar(0),fermion(p). The four-Yukawa scalar-output class is independently evaluated also at scalar(p),fermion(0). p is fully continued, p^2>0. No external hatted momentum or output row is discarded.',
         'dimension':'D=4-2 epsilon, trace(bar metric)=4, trace(hat metric)=-2 epsilon',
         'hat_ratio_definition':'h=hat(p)^2/p^2, used only as a program variable',
         'ordinary_primitive_kernels':results,
         'actual_classical_partner':{
          'full_open_vertex_tensor':'i sqrt(2) C_d (1+gamma5)/2',
          'finite_coefficient':'1/4-h/2',
          'all_epsilon_Gamma_product':'Gamma(1+2 epsilon) Gamma(1-epsilon)^3/Gamma(1-3 epsilon)',
          'all_epsilon_rational_coefficient':str(s.factor(expected_partner)),
          'source_density_identical_Majorana_factor':'1/2 times the displayed open two-fermion vertex'},
         'independent_periods':{'ordinary':'1/6','partner':'1/4'},
         'scope':'Exactly evaluated ordinary primitive source and actual classical-partner families. This is not the full two-loop physical supercharge.'}


def main():
 parser=argparse.ArgumentParser()
 parser.add_argument('--check',action='store_true')
 args=parser.parse_args()
 result=certificate()
 encoded=json.dumps(result,indent=2)+'\n'
 target=Path(__file__).with_suffix('.json')
 if args.check:
  assert target.read_text()==encoded,'Primitive-integral certificate differs from exact regeneration'
 else:
  target.write_text(encoded)
 print(json.dumps({'all_checks_passed':True,'check_count':result['check_count'],
                   'ordinary_scalar_finite':result['ordinary_primitive_kernels']['scalar_source']['finite_full_hat_coefficient'],
                   'ordinary_open_finite':result['ordinary_primitive_kernels']['open_source']['finite_full_hat_coefficient'],
                   'ordinary_auxiliary_finite':result['ordinary_primitive_kernels']['auxiliary_source']['finite_full_hat_coefficient'],
                   'ordinary_exchanged_finite':result['ordinary_primitive_kernels']['exchanged_scalar_source']['finite_full_hat_coefficient'],
                   'partner_finite':result['actual_classical_partner']['finite_coefficient']}),flush=True)


if __name__=='__main__':
 main()
