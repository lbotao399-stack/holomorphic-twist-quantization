#!/usr/bin/env python3
"""Independent exact scope and angular-denominator check for the g^3 DR packet.

No tensor output from the main runner is imported.  This enumerates all
renormalizable pure-SYM one-particle-irreducible one-loop rings with a barlambda*barlambda source,
exactly one Delta0 insertion and L,V,V external fields.
"""
from itertools import product, permutations, combinations_with_replacement
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import sys
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'stage25'))
import conventions as cv

source=('L','L')
delta=('L','L','L')
vertices={'gg':(('L','V','L'),1),'3g':(('V','V','V'),1),
          'ghost':(('cb','V','c'),1),'4g':(('V','V','V','V'),2)}
parity={'L':1,'V':0,'c':1,'cb':1}
external=('L','V','V')
checks={}

def check(name,value):
    checks[name]=bool(value)
    if not value: raise AssertionError(name)

def line(a,b):
    return (a==b and a in ('L','V')) or {a,b}=={'c','cb'}

def analyse(sequence):
    terms=[source]+[delta if v=='Delta0' else vertices[v][0] for v in sequence]
    count=0
    signs=Counter()
    for legs in product(*[tuple(permutations(range(len(t)),2)) for t in terms]):
        edges=[((0,legs[0][0]),(1,legs[1][0]))]
        edges += [((i,legs[i][1]),(i+1,legs[i+1][0])) for i in range(1,len(terms)-1)]
        edges += [((len(terms)-1,legs[-1][1]),(0,legs[0][1]))]
        if not all(line(terms[a][b],terms[c][d]) for (a,b),(c,d) in edges): continue
        free=[(vi,si) for vi,t in enumerate(terms) for si in range(len(t)) if si not in legs[vi]]
        if sorted(terms[v][i] for v,i in free)!=sorted(external): continue
        for assignment in permutations(range(3)):
            if any(terms[v][i]!=external[e] for (v,i),e in zip(free,assignment)): continue
            positions={};par=[]
            for vi,t in enumerate(terms):
                for si,f in enumerate(t): positions[vi,si]=len(par);par.append(parity[f])
            order=[]
            for a,b in edges:
                order.extend(sorted((positions[a],positions[b])))
            order += [positions[free[assignment.index(e)]] for e in range(3)]
            ferm=[x for x in order if par[x]]
            inversions=sum(x>y for i,x in enumerate(ferm) for y in ferm[i+1:])
            signs[str((-1)**inversions)]+=1
            count+=1
    return {'labelled_ring_attachments_before_orientation_half':count,
            'Grassmann_sign_counts':dict(signs)}

report={}
for length in range(1,3):
    for ordinary in product(vertices,repeat=length):
        if sum(vertices[v][1] for v in ordinary)!=2: continue
        for pos in range(length+1):
            seq=ordinary[:pos]+('Delta0',)+ordinary[pos:]
            r=analyse(seq)
            report[','.join(seq)]=r
            should=(length==2 and ordinary==('gg','gg'))
            check('species_'+','.join(seq),bool(r['labelled_ring_attachments_before_orientation_half'])==should)
allowed={seq:r for seq,r in report.items() if r['labelled_ring_attachments_before_orientation_half']}
check('three_ordered_sequences',len(allowed)==3)
check('288_labelled_attachments',sum(v['labelled_ring_attachments_before_orientation_half'] for v in allowed.values())==288)

# Any xi mixing cb*L has antighost excess +1; ordinary interactions are balanced.
check('all_ordinary_ghost_excess_zero',all(t.count('cb')==t.count('c') for t,_ in vertices.values()))
check('source_delta_external_ghost_excess_zero',all(t.count('cb')==t.count('c') for t in (source,delta,external)))
check('one_mixing_excess_one',('cb','L').count('cb')-('cb','L').count('c')==1)

n=s.symbols('n')
D=(4+n)*(6+n)
a0=s.simplify(1/D).subs(n,0)
a1=s.diff(1/D,n).subs(n,0)
check('rank4_angular_constant',a0==s.Rational(1,24))
check('rank4_angular_derivative',a1==-s.Rational(5,288))
R0,R1=s.symbols('R0 R1')
finite=s.expand(-2*(a0*R1+a1*R0))
check('angular_pole_factor_finite_formula',finite==-R1/12+5*R0/144)
check('pole_zero_removes_denominator_correction',finite.subs(R0,0)==-R1/12)
check('angular_pole_factor_R0_control',finite.subs({R0:1,R1:0})==s.Rational(5,144))

# This is an angular pole-factor contribution, not a full massive finite
# amplitude when R0 is nonzero. The radial O(n) term cancels the angular one.
radial=s.rf(2+n/2,2)/s.factorial(3)
check('rank4_exact_radial_factor',s.expand(radial)==1+5*n/12+n**2/24)
check('rank4_radial_angular_cancellation',s.cancel(radial/D-s.Rational(1,24))==0)
radial_finite=s.expand(-2*s.diff(radial,n).subs(n,0)*a0)
check('rank4_radial_cancels_angular_R0',radial_finite==-s.Rational(5,144))
check('negative_control_angular_only_is_not_full_finite',
      finite.subs({R0:1,R1:0})!=0 and finite.subs({R0:1,R1:0})+radial_finite==0)
eps=s.symbols('epsilon')
full_gamma=s.rf(2-eps,2)*s.gamma(eps)/(s.factorial(3)*(4-2*eps)*(6-2*eps))
check('rank4_exact_gamma_radial_identity',s.simplify(full_gamma-s.gamma(eps)/24)==0)

# The n^0 coefficient vanishes before the loop integral by the four-dimensional
# Fierz identity. F_abc and the Grassmann reordering both change sign, so the
# surviving spinor tensor is its complete symmetrization in its three slots.
Cg=[cv.C4*g for g in cv.GAMMA]
fierz_tensor={ix:s.simplify(-s.I/2*sum(Cg[m][ix[0],ix[2]]*(cv.XI4.T*Cg[m])[0,ix[1]] for m in range(4)))
              for ix in product(range(4),repeat=3)}
for ix in fierz_tensor:
    residual=s.simplify(sum(fierz_tensor[tuple(ix[t] for t in perm)] for perm in permutations(range(3))))
    check('four_dimensional_Fierz_'+''.join(map(str,ix)),residual==0)
check('negative_control_missing_Fierz_term',fierz_tensor[1,2,3]+fierz_tensor[1,3,2]==0 and fierz_tensor[1,2,3]!=0)

out={'scope':'all one-particle-irreducible one-loop pure-SYM rings at g^3 and xi^1 for barlambda*barlambda -> L V V',
     'allowed_sequences':allowed,'excluded_sequences':{k:v for k,v in report.items() if not v['labelled_ring_attachments_before_orientation_half']},
     'angle_denominator':'(4+n)*(6+n)',
     'raw_nonzero_bar_Fierz_tensor':{','.join(map(str,k)):str(v) for k,v in fierz_tensor.items() if v},
     'coefficient_n0':str(a0),'coefficient_n1':str(a1),
     'angular_pole_factor_contribution_with_unaveraged_numerator':str(finite),
     'radial_factor_relative_to_its_pole':str(s.expand(radial)),
     'radial_R0_contribution':str(radial_finite*R0),
     'full_radial_angular_gamma_identity':'Gamma(epsilon)/24 times the common (4*pi*mu^2/Delta)^epsilon/(16*pi^2) factor',
     'physical_use_requires':'R0=0 separately at fixed tensor rank and fixed source/vertex-sequence sector; no unequal-rank pole cancellation may be used',
     'physical_evanescent_finite_when_R0_zero':'-R1/12',
     'all_checks_pass':all(checks.values()),'check_count':len(checks),'checks':checks,
     'scope_limitations':['This verifies topology and dimension dependence, not tensor amplitudes.',
                         'Finite composite-source normalization remains a declared prescription.',
                         'No uncomputed higher order or other pair is included.']}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:out[k] for k in ('allowed_sequences','angular_pole_factor_contribution_with_unaveraged_numerator','check_count','all_checks_pass')},indent=2))
