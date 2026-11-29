#!/usr/bin/env python3
"""Original source-triangle classes in the two-loop chiral census.

Both full continued source tensors are integrated before taking poles.
The unique mixed-source proper counterterm is evaluated and sewn with
its actual open outer numerator. No auxiliary field is eliminated.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import itertools
import json
from math import factorial
from pathlib import Path
import sys

import sympy as sp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage30'))
import chiral_two_loop_source as SOURCE
import chiral_primitive_integrals as INTEGRALS
import chiral_primitive_sources as PRIMITIVES

e,h=INTEGRALS.e,INTEGRALS.h


def target_flavours():
    return {
        'holomorphic_source_triangle':SOURCE.canonical_factors((
            ('bar_y','ell','a','b'),('y','i','c','d'),
            ('y','a','c','j'),('y','b','d','k'))),
        'mixed_source_triangle':SOURCE.canonical_factors((
            ('bar_y','a','b','j'),('y','ell','a','c'),
            ('y','i','b','d'),('y','c','d','k'))),
    }


@lru_cache(None)
def original_matchings():
    names=('ordinary_source',)+('holomorphic_Yukawa',)*3+('antiholomorphic_Yukawa',)
    species=(('Pb','M'),)+tuple(SOURCE.ACTION[name] for name in names[1:])
    slots=[(v,j) for v,row in enumerate(species) for j in range(len(row))]
    fields={slot:species[slot[0]][slot[1]] for slot in slots}
    targets={v:k for k,v in target_flavours().items()}
    records={name:[] for name in targets.values()}
    for outside in itertools.permutations(slots,2):
        if tuple(fields[s] for s in outside)!=('P','M'):continue
        for lines in SOURCE.pairings([s for s in slots if s not in outside],fields):
            if not SOURCE.irreducible(set(range(5)),lines):continue
            flavour=SOURCE.canonical_factors(SOURCE.tensor_flavour(names,species,outside,lines))
            if flavour not in targets:continue
            chain=[0];current=(0,1)
            while current!=outside[1]:
                edge=next(edge for edge in lines if current in edge)
                other=edge[1] if edge[0]==current else edge[0]
                chain.append(other[0])
                current=(other[0],3-other[1])
            assert len(chain)==5 and chain[3]==outside[0][0]
            assert {frozenset((a[0],b[0])) for a,b in lines if fields[a]!='M'}=={
                frozenset((0,chain[2])),frozenset((chain[1],chain[4]))}
            expected_anti=chain[4] if targets[flavour]=='holomorphic_source_triangle' else chain[1]
            assert expected_anti==4
            proper=SOURCE.proper_candidates(names,species,outside,lines)
            assert len(proper)==1 and proper[0]['role']=='source' and proper[0]['superficial_degree']==0
            records[targets[flavour]].append({
                'external':outside,'lines':lines,'chain':tuple(chain),
                'wick_sign':PRIMITIVES.wick_sign(slots,fields,lines,outside),
                'proper_ultraviolet_candidates':proper,
            })
    assert all(len(rows)==96 for rows in records.values())
    return names,species,fields,records


def literal_replay(hat_directions,state_number):
    original,contract=SOURCE.ORIGINAL,SOURCE.OPEN.contract
    size,charge,left,gamma=PRIMITIVES.full_clifford(hat_directions)
    right=sp.eye(charge.rows)-left
    state=(sp.eye(size)[:,0] if state_number==0 else
           sp.Matrix([sp.Rational(3,5),sp.Rational(4,5)]+[0]*(size-2)))
    row=sp.kronecker_product(sp.eye(4)[0,:],state.T)
    k=sp.Matrix([1,2,3,4]+[2+a for a in range(hat_directions)])
    ell=sp.Matrix([3,1,-2,2]+[1+a for a in range(hat_directions)])
    p=sp.Matrix([2,-1,1,3]+[3-2*a for a in range(hat_directions)])
    q=ell-k-p
    slash=lambda vector,indices:sum((vector[j]*gamma[j] for j in indices),sp.zeros(charge.rows))
    barred=range(4);hatted=range(4,len(gamma));full=range(len(gamma))
    names,species,fields,records=original_matchings()
    checks=[]
    for name,graphs in records.items():
        total=sp.zeros(1,charge.rows)
        for graph in graphs:
            tensors=[([(0,1)],original.E.array(list(row)))]
            tensors += [([(v,1),(v,2)],original.E.array(
                (charge*left/2 if v!=4 else -charge*right/2).tolist())) for v in range(1,5)]
            for a,b in graph['lines']:
                if fields[a]!='M':continue
                for index,(first,last) in enumerate(zip(graph['chain'],graph['chain'][1:])):
                    if {a[0],b[0]}=={first,last}:
                        momentum=(k,ell,q,q)[index]
                        if a[0]!=first:momentum=-momentum
                        break
                else:raise AssertionError('Unrouted original fermion edge')
                tensors.append(([a,b],original.E.array((-sp.I*slash(momentum,full)*charge.inv()).tolist())))
            value=contract(tensors,[graph['external'][1]])
            total += sp.Rational(graph['wick_sign'],factorial(3))*sp.Matrix(
                1,charge.rows,[original.E.QQ_I.to_sympy(value[j]) for j in range(charge.rows)])
        if name=='holomorphic_source_triangle':
            expected=-row*slash(k,hatted)*slash(ell,hatted)*slash(q,hatted)*slash(q,barred)
        else:
            expected=sum(q[j]**2 for j in hatted)*row*slash(k,barred)*slash(ell,barred)
        assert total==sp.expand(expected),(name,hat_directions,state_number,total,expected)
        checks.append({'name':name,'labelled_original_contractions':96,'all_open_entries':charge.rows,
                       'all_entries_agree':True})
    return {'hat_directions':hat_directions,'source_state':state_number,'checks':checks}


def momentum_data():
    variables=sp.symbols('k2 kp2 r2 rp2 kr2')
    x,y,z,t,w=variables
    gram=sp.Matrix([[x,(x+z-w)/2,(y-x-1)/2],
                    [(x+z-w)/2,z,(t-z-1)/2],
                    [(y-x-1)/2,(t-z-1)/2,1]])
    vectors=(sp.Matrix([1,0,0]),sp.Matrix([1,-1,0]),sp.Matrix([0,-1,-1]))
    means=tuple((v.T*gram*sp.Matrix([0,0,1]))[0] for v in vectors)
    dots={(i,j):sp.expand((a.T*gram*b)[0]-means[i]*means[j])
          for i,a in enumerate(vectors) for j,b in enumerate(vectors)}
    return variables,means,dots


def fourth_pairings(indices,means,dots):
    a,b,c,d=indices;n=3-2*e
    products=sp.Matrix([dots[a,b]*dots[c,d],dots[a,c]*dots[b,d],dots[a,d]*dots[b,c]])
    # The three invariant metric coefficients solve the full rank-four
    # trace system. Both tensor metrics and the external means are kept.
    total=sum(products)
    return tuple(sp.factor((products[j]-total/(n+2))/(n*(n-1))) for j in range(3))


def hat_dot_mixed(indices,means,dots):
    a,b,c,d=indices;A,B,C,D=(means[i] for i in indices);n=3-2*e
    aa,bb,cc=fourth_pairings(indices,means,dots)
    return (A*B*C*D*h+(-2*e-h)*C*D*dots[a,b]/n
            +(1-h)*(B*D*dots[a,c]+A*D*dots[b,c])/n
            -h*(B*C*dots[a,d]+A*C*dots[b,d]+A*B*dots[c,d])/n
            -(-2*e-h)*aa-(1-h)*(bb+cc))


def bar_dot_hat_dot(indices,means,dots):
    a,b,c,d=indices;A,B,C,D=(means[i] for i in indices);n=3-2*e
    aa,bb,cc=fourth_pairings(indices,means,dots)
    return (A*B*C*D*h*(1-h)+(3+h)*C*D*h*dots[a,b]/n
            +(-2*e-h)*A*B*(1-h)*dots[c,d]/n
            -h*(1-h)*(B*D*dots[a,c]+B*C*dots[a,d]+A*D*dots[b,c]+A*C*dots[b,d])/n
            +aa*(3+h)*(-2*e-h)+(bb+cc)*h*(1-h))


def holomorphic_average():
    variables,means,dots=momentum_data()
    # Three hatted slashes reduce to three metric terms plus a rank-three
    # antisymmetric word. The latter has zero full one-vector integral.
    value=(hat_dot_mixed((0,1,2,2),means,dots)
           -hat_dot_mixed((0,2,1,2),means,dots)
           +hat_dot_mixed((1,2,0,2),means,dots))
    return variables,sp.factor(value)


def mixed_average():
    variables,means,dots=momentum_data()
    return variables,-bar_dot_hat_dot((0,1,2,2),means,dots)


def normalized_series(signature,rational,loops,highest=0):
    rational=sp.cancel(rational)
    if rational==0:return sp.Integer(0)
    rr=sp.series(rational,e,0,highest+1).removeO().expand()
    low=min(term.as_powers_dict().get(e,0) for term in sp.Add.make_args(rr))
    assert sum(c*power for c,power in signature)==loops
    order=int(highest-low)
    logarithm=sum(sum(power*(-1)**j*c**j for c,power in signature)*sp.zeta(j)*e**j/j
                  for j in range(2,order+1))
    gamma=sp.series(sp.exp(logarithm),e,0,order+1).removeO()
    return sp.series(rr*gamma,e,0,highest+1).removeO().expand()


def integrated():
    results={}
    logarithm=sp.Symbol('log_p_squared_over_mu_squared')
    for name,average in (('holomorphic_source_triangle',holomorphic_average),
                         ('mixed_source_triangle',mixed_average)):
        exact,raw,ledger=INTEGRALS.integrate_average(average,(1,1,1,2,1))
        bare=sp.series(raw*sp.exp(-2*e*logarithm),e,0,1).removeO().expand()
        cograph=sp.Integer(0)
        strict_exact=sp.Integer(0)
        if name=='mixed_source_triangle':
            strict_exact=(h-1)*sp.gamma(1+e)*sp.gamma(1-e)**2/(2*e*(1-2*e)*sp.gamma(1-2*e))
            pieces=INTEGRALS.gamma_decomposition(strict_exact)
            cograph=sum(normalized_series(sig,rat,1) for sig,rat in pieces.items())
            cograph=sp.series(cograph*sp.exp(-e*logarithm),e,0,1).removeO().expand()
        prepared=sp.expand(bare+cograph)
        expected_pole=sp.Integer(0) if name.startswith('holomorphic') else -sp.Rational(1,4)
        assert all(prepared.coeff(e,j)==0 for j in (-3,-2))
        assert sp.simplify(prepared.coeff(e,-1)-expected_pole)==0
        assert not prepared.coeff(e,-1).has(h,logarithm)
        expected_finite=((12*sp.zeta(3)-29+(12*sp.zeta(3)-9)*h)/60
                         if name.startswith('holomorphic') else
                         sp.Rational(1,24)+h*logarithm/2+(24*sp.zeta(3)-73)*h/60
                         +(12*sp.zeta(3)-9)*h**2/60)
        assert sp.simplify(prepared.coeff(e,0)-expected_finite)==0
        result={'full_numerator':'-s_plus hat-slash(k) hat-slash(ell) hat-slash(ell-k-p) bar-slash(ell-k-p)' if name.startswith('holomorphic') else
                '+hat(ell-k-p)^2 s_plus bar-slash(k) bar-slash(ell)',
                'five_denominator_powers':[1,1,1,2,1],
                'angular_monomials':ledger,
                'all_epsilon_Gamma_coefficients':[{'signature':[(int(c),int(power)) for c,power in sig],
                                                  'coefficient':str(rat)} for sig,rat in sorted(exact.items())],
                'exact_strict_cograph':str(strict_exact),
                'overall_strict_source_counterterm':str(-expected_pole/e),
                'Laurent_coefficients':{key:{str(j):str(sp.factor(expr.coeff(e,j))) for j in (-3,-2,-1,0)}
                                        for key,expr in (('bare',bare),('strict_proper_cograph',cograph),('prepared',prepared))},
                'finite_restoring_insertions':'zero independent finite source changes; no same-flavour bulk restoring graph',
                'full_open_output':'s_plus hat-slash(p) bar-slash(p)/p^2' if name.startswith('holomorphic') else 's_plus'}
        results[name]=result
    return results


def certificate():
    names,species,fields,records=original_matchings()
    replays=[literal_replay(n,state) for n,state in itertools.product((1,3),(0,1))]
    n=sp.Symbol('transverse_dimension')
    products=sp.symbols('first_trace second_trace third_trace')
    coefficients=sp.Matrix([(value-sum(products)/(n+2))/(n*(n-1)) for value in products])
    trace_matrix=sp.Matrix(3,3,lambda i,j:n**2 if i==j else n)
    assert all(sp.factor(value)==0 for value in trace_matrix*coefficients-sp.Matrix(products))
    for name,rows in records.items():
        external_species=['M','P'] if name.startswith('holomorphic') else ['M','Pb']
        assert all(row['proper_ultraviolet_candidates'][0]['external_species']==external_species for row in rows)
    mixed_triangle_pole=sp.limit(e*(-4/(4-2*e))*sp.gamma(e),e,0)
    holomorphic_triangle_pole=sp.limit(e*(-2*e/(4-2*e))*sp.gamma(e),e,0)
    assert mixed_triangle_pole==-1 and holomorphic_triangle_pole==0
    k,ell,p=sp.symbols('k ell p');q=ell-k-p
    balances=(k-k-p+p,-k+ell+k-ell,-ell+q+k+p,-q+q,-q-k+ell-p)
    assert all(sp.expand(value)==0 for value in balances)
    soft={
        'k=0':2-2*e,'k=-p':1-2*e,'r=0':1-2*e,'r=-p':1-2*e,'k=r':2-2*e,
        '(k,r)=(0,0)':3-4*e,'(k,r)=(-p,-p)':2-4*e,
        '(k,r)=(0,-p)':4-4*e,'(k,r)=(-p,0)':3-4*e}
    assert all(value.subs(e,sp.Rational(1,2))>-1 for value in soft.values())
    # Every fixed scalar kinetic restoring tensor has a pair of repeated
    # internal indices between its two Yukawa tensors. Neither new
    # flavour graph has such a double connection.
    for flavour in target_flavours().values():
        for a,b in itertools.combinations(flavour,2):
            assert len((set(a[1:])&set(b[1:]))-{'i','j','k','ell'})<2
    return {'scope':'Original ordinary source classes0 and13; g=0, massless, y^3 bar_y, scalar(0),fermion(p), p^2>0.',
            'source_flavour_tensors':target_flavours(),
            'original_matchings':records,'full_original_matrix_replays':replays,
            'proper_source_poles':{'holomorphic_source_triangle':str(holomorphic_triangle_pole),
                                   'mixed_source_triangle':str(mixed_triangle_pole)},
            'independent_tensor_trace_system':{'dimension':str(n),'all_three_equations_agree':True},
            'original_vertex_momentum_balances':[str(sp.expand(value)) for value in balances],
            'soft_radial_powers':{name:str(value) for name,value in soft.items()},
            'common_absolute_convergence_strip':'0 < Re(epsilon) < 1/2 for both original graphs and nonzero cograph',
            'finite_bulk_restoration_audit':'No double-index flavour connection for a quadratic insertion. A scalar quartic insertion has no internal fermion endpoint and cannot form a 1PI graph with this source/output. The already fixed pure-superpotential finite Yukawa vertex is zero. Independent finite source changes are zero in the stated prescription.',
            'integrated_kernels':integrated(),
            'all_checks_passed':True}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--integrals-only',action='store_true')
    args=parser.parse_args()
    if args.integrals_only:
        print(json.dumps(integrated(),indent=2,sort_keys=True));return
    result=certificate();encoded=json.dumps(result,indent=2,sort_keys=True)+'\n'
    target=Path(__file__).with_suffix('.json')
    if args.check:assert target.read_text()==encoded,'Source-triangle certificate changed'
    else:target.write_text(encoded)
    print(json.dumps({'all_checks_passed':True,'original_contractions':192,
                      'full_matrix_replays':len(result['full_original_matrix_replays']),
                      'prepared_Laurent':{key:value['Laurent_coefficients']['prepared']
                                          for key,value in result['integrated_kernels'].items()}}))


if __name__=='__main__':main()
