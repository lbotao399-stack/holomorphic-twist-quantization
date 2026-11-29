#!/usr/bin/env python3
"""Independent formula checks for the completed two-derivative source packet."""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sympy as sp
import chiral_derivative_higher as H

def certificate():
    checks={}
    def equal(name, actual, expected):
        difference=sp.factor(sp.expand(actual-expected))
        if difference != 0:
            difference=sp.simplify(difference)
        checks[name]=difference == 0
        assert checks[name],(name,difference)
    epsilon=sp.Symbol('epsilon')
    components=sp.symbols('p0:8')
    p=[sum(H.F.CV.SIG[mu][0,a]*components[mu] for mu in range(4)) for a in range(2)]
    q=[sum(H.F.CV.SIG[mu][0,a]*components[4+mu] for mu in range(4)) for a in range(2)]
    p2=sum(x*x for x in components[:4])
    q2=sum(x*x for x in components[4:])
    qslash=sum((components[4+mu]*H.F.CV.GAMMA[mu] for mu in range(4)),sp.zeros(4))
    for d in range(2):
        equal(f'gamma_row_{d}',qslash[0,2+d],sp.I*sum(H.F.CV.EPS_UP[d,e]*q[e] for e in range(2)))
    for a,b in itertools.product(range(2),repeat=2):
        computed=H.independent_partner_bubble((a,),(b,),epsilon)
        for c,d in itertools.product(range(4),repeat=2):
            expected=sp.S.Zero
            if c>=2 and d>=2:
                expected=sp.I/(3-2*epsilon)*(
                    ((1-epsilon)*int(c-2==b)*q[a]-(2-epsilon)*int(c-2==a)*q[b])
                    *sum(H.F.CV.EPS_UP[d-2,e]*q[e] for e in range(2))*q2**(-epsilon)
                    -((1-epsilon)*int(d-2==b)*p[a]-(2-epsilon)*int(d-2==a)*p[b])
                    *sum(H.F.CV.EPS_UP[c-2,e]*p[e] for e in range(2))*p2**(-epsilon))
            equal(f'full_partner_formula_{a}{b}_{c}{d}',computed.get(('trace',(c,d)),0),expected)
    equal('first_beta_ratio_finite',sp.diff((1-epsilon)/(3-2*epsilon),epsilon).subs(epsilon,0),-sp.Rational(1,9))
    equal('second_beta_ratio_finite',sp.diff((2-epsilon)/(3-2*epsilon),epsilon).subs(epsilon,0),sp.Rational(1,9))

    # Direct Dirichlet integration, independent of the production moment routine.
    x0,x1,x2=sp.symbols('x0 x1 x2')
    def integrate(poly):
        return sp.expand(2*sum(value*sp.prod(sp.factorial(j) for j in powers)
                              /sp.factorial(sum(powers)+2)
                              for powers,value in sp.Poly(sp.expand(poly),x0,x1,x2).terms()))
    def density(left,right):
        value=sp.prod(sp.I*(x0*p[a]+(x0+x1)*q[a]) for a in left)
        value*=sp.prod(sp.I*((x1+x2)*p[a]+x2*q[a]) for a in right)
        directed=integrate(value)
        exchange={components[j]:components[(j+4)%8] for j in range(8)}
        return sp.expand((directed+directed.subs(exchange,simultaneous=True))/2)
    equal('undifferentiated_density',density((),()),1)
    for a in range(2):
        equal(f'one_derivative_left_{a}',density((a,),()),sp.I*(p[a]+q[a])/2)
        equal(f'one_derivative_right_{a}',density((),(a,)),sp.I*(p[a]+q[a])/2)
    for a,b in itertools.product(range(2),repeat=2):
        mixed=-(p[a]*p[b]+q[a]*q[b])/6-(p[a]*q[b]+p[b]*q[a])/4
        same=-(p[a]*p[b]+q[a]*q[b])/3-(p[a]*q[b]+p[b]*q[a])/4
        equal(f'mixed_local_formula_{a}{b}',density((a,),(b,)),mixed)
        equal(f'left_local_formula_{a}{b}',density((a,b),()),same)
        equal(f'right_local_formula_{a}{b}',density((),(a,b)),same)
        equal(f'translation_of_single_derivative_{a}{b}',same+mixed,
              -(p[a]+q[a])*(p[b]+q[b])/2)
        equal(f'translation_of_undifferentiated_{a}{b}',2*same+2*mixed,
              -(p[a]+q[a])*(p[b]+q[b]))
    return {'scope':'Independent symbolic checks of the full nonlocal mixed partner, direct simplex moments and all three displayed two-derivative local formulas; does not extend the ordinary Ward proof beyond degree two',
            'all_checks_pass':all(checks.values()),'check_count':len(checks),'checks':checks}

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    data=certificate()
    text=json.dumps(data,indent=2,sort_keys=True)+'\n'
    path=Path(__file__).with_suffix('.json')
    if args.check: assert path.read_text()==text
    else: path.write_text(text)
    print(json.dumps({'all_checks_pass':True,'check_count':data['check_count']},sort_keys=True))

