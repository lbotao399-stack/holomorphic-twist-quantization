#!/usr/bin/env python3
"""Local homotopy on every original polynomial jet source.

All 40 literal field/antifield coordinates are retained.  Fourier momenta
remain algebraically independent.  No charge cutoff, inverse derivative,
state restriction, or fitted action coefficient is used.

The finite polynomial in {Q_linear,h} is the implementation of the
field-degree interpolation proved in all_source_theorem.md.  The Gaussian
checks additionally evaluate its quantum conjugation with the original
contact contraction, including nonzero negative-charge source products.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import hashlib
import json
import sys

import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'stage23'),str(ROOT/'stage2')]
import manuscript_cubic as MC

Exact=MC.Exact


@lru_cache(None)
def interpolation(m):
    """Coefficients of [1-prod_(k=1)^m(1-t/k)]/t, a polynomial."""
    polynomial=[Fraction(1)]
    for k in range(1,m+1):
        new=[Fraction(0)]*(len(polynomial)+1)
        for j,value in enumerate(polynomial):
            new[j]+=value
            new[j+1]-=value/k
        polynomial=new
    return tuple(-value for value in polynomial[1:])


class OriginalLocalHomotopy:
    def __init__(self):
        self.md=MC.Modes()
        self.S=self.md.S
        self.data={kind:MC.free.data(kind) for kind,_ in MC.BLOCKS}
        self.qcols,_=self.md.lifted(self.data,'M',self.md.modes)
        self.hcols,_=self.md.lifted(self.data,'h',self.md.modes)
        self.Q=self.S.derivation(self.qcols,1)
        self.h=self.S.derivation(self.hcols,1)
        ncols={}
        for mode in self.md.modes:
            offset=self.md.idx[mode]*MC.NP
            for j in range(MC.NP):
                source={(offset+j,):Exact.const(1)}
                value=self.S.add(self.Q(self.h(source)),self.h(self.Q(source)))
                ncols[offset+j]={m[0]:c for m,c in value.items()}
        self.N=self.S.derivation(ncols,0)
        self.ncols=ncols
        self.Delta=lambda p:self.S.scale(-1,self.S.laplacian(1)(p))
        self.contact=lambda p:self.S.scale(Exact.const(Fraction(-1,2)),
                               self.S.add(self.h(self.Delta(p)),self.Delta(self.h(p))))

    def homogeneous(self,p):
        groups={}
        for monomial,coefficient in p.items():
            groups.setdefault(len(monomial),{})[monomial]=coefficient
        return groups

    def H(self,p):
        out={}
        for m,part in self.homogeneous(p).items():
            value=self.h(part)
            for coefficient in interpolation(m):
                out=self.S.add(out,self.S.scale(Exact.const(coefficient),value))
                value=self.N(value)
        return out

    def retained_polynomial(self,p):
        """Full original-field polynomial prod_(k=1)^m(1-N/k)p.

        This is evaluated on all original coordinates, without deleting
        a field or applying an external-state restriction.
        """
        out={}
        for m,part in self.homogeneous(p).items():
            value=part
            for k in range(1,m+1):
                value=self.S.sub(value,self.S.scale(Exact.const(Fraction(1,k)),self.N(value)))
            out=self.S.add(out,value)
        return out

    def power(self,operation,p,n):
        for _ in range(n):p=operation(p)
        return p

    def quantum_H(self,p,n):
        out={}
        for a in range(n+1):
            b=n-a
            value=self.power(self.contact,self.H(self.power(self.contact,p,b)),a)
            out=self.S.add(out,self.S.scale(Exact.const(Fraction((-1)**a,factorial(a)*factorial(b))),value))
        return out

    def serialize(self,p):
        return [{'fields':self.md.describe(m),'coefficient':str(c)} for m,c in sorted(p.items())]

    def monomial(self,fields):
        out={():Exact.const(1)}
        for mode,j in fields:
            out=self.S.mul(out,{(self.md.idx[mode]*MC.NP+j,):Exact.const(1)})
        return out


def main():
    model=OriginalLocalHomotopy();S=model.S
    checks={}
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    t=sp.Symbol('t')
    for m in range(1,13):
        polynomial=sum(sp.Rational(c.numerator,c.denominator)*t**j for j,c in enumerate(interpolation(m)))
        check(f'interpolation_degree_{m}',
              all(sp.expand(k*polynomial.subs(t,k)-1)==0 for k in range(1,m+1)))
    original_fields=[]
    for j in range(MC.NP):
        p=model.monomial([('k1',j)])
        check('generator_square_zero_'+MC.NAMES[j],not model.Q(model.Q(p)))
        check('generator_idempotent_count_'+MC.NAMES[j],not S.sub(model.N(model.N(p)),model.N(p)))
        check('generator_h_square_zero_'+MC.NAMES[j],not model.h(model.h(p)))
        check('generator_h_Q_h_'+MC.NAMES[j],not S.sub(model.h(model.Q(model.h(p))),model.h(p)))
        check('generator_h_retained_'+MC.NAMES[j],not model.h(model.retained_polynomial(p)))
        check('generator_retained_h_'+MC.NAMES[j],not model.retained_polynomial(model.h(p)))
        original_fields.append({'field':MC.NAMES[j],
                                'h':model.serialize(model.h(p)),
                                'count':model.serialize(model.N(p)),
                                'retained_polynomial':model.serialize(model.retained_polynomial(p))})
    # Exhaust all field/antifield monomials of arity at most two, then every
    # pair carrying two independent original Fourier labels.
    local=MC.Space(MC.PARITY,[])
    polynomials=[{m:Exact.const(1)} for m in local.monomials(2)]
    for i,j in product(range(MC.NP),repeat=2):
        polynomials.append(model.monomial([('k1',i),('p1',j)]))
    free_failures=[]
    for number,p in enumerate(polynomials):
        lhs=S.add(model.Q(model.H(p)),model.H(model.Q(p)))
        rhs=S.sub(p,model.retained_polynomial(p))
        if S.sub(lhs,rhs) or model.H(model.H(p)):
            free_failures.append(number)
    check('all_original_arity_zero_one_two_homotopies',not free_failures)
    print('local homotopies',len(polynomials),'failures',len(free_failures),flush=True)

    # All complete field/antifield pairs, including their unrestricted
    # negative-charge sources, verify the original BV Gaussian algebra.
    gaussian_failures=[]
    for i,j in product(range(MC.NP),repeat=2):
        p=model.monomial([('k1',i),('-k1',j)])
        if S.add(model.Q(model.Delta(p)),model.Delta(model.Q(p))):
            gaussian_failures.append(['Q_Delta',i,j])
        if model.contact(model.retained_polynomial(p)):
            gaussian_failures.append(['contact_retained',i,j])
        # The hbar coefficient of the complete Gaussian contraction identity.
        lhs=S.add(model.Q(model.quantum_H(p,1)),model.quantum_H(model.Q(p),1),
                  model.Delta(model.H(p)),model.H(model.Delta(p)))
        rhs=S.scale(-1,model.retained_polynomial(model.contact(p)))
        if S.sub(lhs,rhs):gaussian_failures.append(['quantum_homotopy',i,j])
    check('all_1600_original_pair_Gaussian_identities',not gaussian_failures)
    print('Gaussian original pairs',1600,'failures',len(gaussian_failures),flush=True)

    # Literal negative-charge antifield source with arbitrary bosonic
    # multiplicities. These are not BPS-letter endpoints.
    examples=[]
    for r,s in ((0,0),(1,1),(2,2),(3,3)):
        p=model.monomial([('k1',14)]+[('k1',15)]*r
                        +[('-k1',32)]+[('-k1',19)]*s)
        coefficients=[]
        bound=(2+r+s)//2
        for n in range(bound+1):
            value=model.quantum_H(p,n)
            lhs=S.add(model.Q(value),model.quantum_H(model.Q(p),n))
            if n:
                lhs=S.add(lhs,model.Delta(model.quantum_H(p,n-1)),model.quantum_H(model.Delta(p),n-1))
            rhs=S.scale(Exact.const(Fraction(-1,factorial(n))),
                        model.retained_polynomial(model.power(model.contact,p,n)))
            if n==0:rhs=S.add(rhs,p)
            check(f'negative_charge_source_gaussian_r{r}_s{s}_hbar{n}',not S.sub(lhs,rhs))
            coefficients.append({'hbar_order':n,'homotopy':model.serialize(value),
                                 'retained_Gaussian_contact':model.serialize(S.scale(Exact.const(Fraction(1,factorial(n))),
                                                           model.retained_polynomial(model.power(model.contact,p,n))))})
        examples.append({'source_product':model.serialize(p),'r':r,'s':s,'coefficients':coefficients})
        print('negative-charge source',r,s,'orders',bound,flush=True)
    check('nonzero_quantum_homotopy_coefficient',any(row['homotopy'] for ex in examples for row in ex['coefficients'] if row['hbar_order']))
    odd_pair=model.monomial([('k1',14),('-k1',32)])
    boson_pair=model.monomial([('k1',15),('-k1',19)])
    odd_contact=model.contact(odd_pair);boson_contact=model.contact(boson_pair)
    check('literal_negative_charge_contact_nonzero',bool(odd_contact))
    check('literal_auxiliary_contact_nonzero',bool(boson_contact))
    wrong=S.sub(S.add(model.Q(model.h(boson_pair)),model.h(model.Q(boson_pair))),
                S.sub(boson_pair,model.retained_polynomial(boson_pair)))
    check('negative_control_generator_h_is_not_polynomial_homotopy',bool(wrong))
    output={'title':'Explicit local contraction on the complete original polynomial jet algebra',
            'literal_action':'stage23/manuscript_cubic.py and its Stage22 free-action certificate',
            'all_original_coordinates':MC.NAMES,'coefficient_field':'Q(i,sqrt(2))[q0,q1,q2,q3,p0,p1,p2,p3]',
            'no_charge_restriction':True,'no_inverse_derivative':True,'no_external_field_restriction':True,
            'interpolation':{str(m):[str(c) for c in interpolation(m)] for m in range(1,13)},
            'full_original_generator_homotopy':original_fields,
            'free_polynomials_tested':len(polynomials),'free_failures':free_failures,
            'Gaussian_original_pairs_tested':1600,'Gaussian_failures':gaussian_failures,
            'negative_charge_source_examples':examples,
            'literal_odd_contact':model.serialize(odd_contact),'literal_auxiliary_contact':model.serialize(boson_contact),
            'wrong_unnormalized_homotopy_residual':model.serialize(wrong),
            'scope':'Free original-field Gaussian identities and explicit local polynomial contraction. Interacting all-order and all-source arguments are in all_source_theorem.md; no finite check is substituted for them.',
            'checks':checks,'check_count':len(checks),'all_pass':all(checks.values()),
            'sha256_inputs':{str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (ROOT/'stage23/manuscript_cubic.py',ROOT/'stage23/manuscript_free.py',
                                          ROOT/'stage22/homotopy-bridge-manuscript.py')}}
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'check_count':len(checks),'all_pass':all(checks.values()),
                      'literal_odd_contact':output['literal_odd_contact'],
                      'literal_auxiliary_contact':output['literal_auxiliary_contact']},indent=2))


if __name__=='__main__':main()
