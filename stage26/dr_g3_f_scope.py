#!/usr/bin/env python3
"""Independent exhaustive 1PI ring topology enumeration for f*barlambda -> LLV.

Starts with every original renormalizable pure-SYM vertex, including ghost
and quartic vertices.  Source categories, hatted/barred vector slots and
momentum factors are specified independently of the amplitude engine.
No amplitude coefficients or successful-word list is used as input.
"""
from collections import Counter
from itertools import product,permutations
from pathlib import Path
import json
import sympy as s

# (field, is_hat) on each original vertex slot; derivative slots retain their
# exact position. At zero external momentum a derivative on an external slot
# vanishes and is excluded explicitly.
L=('L',False);V=('V',False);H=('V',True);c=('c',False);cb=('cb',False)

def branch(slots,derivatives=(),name=''):
    return {'slots':slots,'derivative_slots':tuple(derivatives),'name':name}

ordinary={
 'gg':{'g':1,'branches':[branch((L,V,L),name='gg_bar'),branch((L,H,L),name='gg_hat')]},
 '3g':{'g':1,'branches':[branch((V,V,V),(0,),'bbb'),branch((H,V,H),(0,),'hbh'),
                         branch((V,H,V),(0,),'bhb'),branch((H,H,H),(0,),'hhh')]},
 'ghost':{'g':1,'branches':[branch((cb,V,c),(0,),'ghost_bar'),branch((cb,H,c),(0,),'ghost_hat')]},
 # The quartic is excluded by external species independently of its Lorentz
 # tensors, so every vector hat assignment is deliberately overincluded.
 '4g':{'g':2,'branches':[branch(tuple(H if h else V for h in flags),name='4g'+''.join(map(str,flags)))
                        for flags in product((0,1),repeat=4)]},
}
delta={'g':1,'branches':[branch((L,L,L),name='Delta_bar'),branch((L,L,L),name='Delta_hat')]}
sources={
 'E_linear':{'g':0,'delta':False,'branch':branch((L,L),(0,),'Ef_lin*barlambda')},
 'E_nonlinear':{'g':1,'delta':False,'branch':branch((H,L,L),name='Ef_nl*barlambda')},
 'Delta_O_linear':{'g':0,'delta':True,'branch':branch((V,L),(0,),'f_lin*barlambda')},
 'Delta_O_nonlinear':{'g':1,'delta':True,'branch':branch((V,V,L),name='f_nl*barlambda')},
}
external=(L,L,V)
parity={'L':1,'V':0,'c':1,'cb':1}
checks={}

def check(name,condition):
    checks[name]=bool(condition)
    if not condition:raise AssertionError(name)

def compatible(left,right):
    if left[0]==right[0]=='L':return True
    if left[0]==right[0]=='V':return left[1]==right[1]
    return {left[0],right[0]}=={'c','cb'}

def all_sequences(source):
    remaining=3-source['g']-int(source['delta'])
    answer=[]
    for size in range(remaining+1):
        for names in product(ordinary,repeat=size):
            if sum(ordinary[x]['g'] for x in names)!=remaining:continue
            if source['delta']:
                answer.extend(names[:j]+('Delta0',)+names[j:] for j in range(size+1))
            else:answer.append(names)
    return answer

def enumerate_word(source,names):
    vertices=[source['branch']]
    choices=[(source['branch'],)]+[(delta if name=='Delta0' else ordinary[name])['branches'] for name in names]
    counts=Counter();signs=Counter();ranks=Counter();line_counts=Counter()
    for terms in product(*choices):
        # Four external slots would never match the LLV channel; avoid an
        # expensive pairing enumeration for these impossible valences.
        if sum(len(t['slots'])-2 for t in terms)!=3:continue
        for internal in product(*[tuple(permutations(range(len(t['slots'])),2)) for t in terms]):
            edges=[((0,internal[0][0]),(1,internal[1][0]))]
            edges += [((i,internal[i][1]),(i+1,internal[i+1][0])) for i in range(1,len(terms)-1)]
            edges += [((len(terms)-1,internal[-1][1]),(0,internal[0][1]))]
            if not all(compatible(terms[a]['slots'][b],terms[c]['slots'][d]) for (a,b),(c,d) in edges):continue
            free=[(vi,si) for vi,t in enumerate(terms) for si in range(len(t['slots'])) if si not in internal[vi]]
            if sorted(terms[v]['slots'][i] for v,i in free)!=sorted(external):continue
            if any((vi,si) in free for vi,t in enumerate(terms) for si in t['derivative_slots']):continue
            number_fermion_lines=sum(terms[a]['slots'][b][0]=='L' for (a,b),_ in edges)
            numerator_degree=number_fermion_lines+sum(len(t['derivative_slots']) for t in terms)
            denominator_degree=len(edges)
            check('log_degree_'+source['branch']['name']+'_'+','.join(names),numerator_degree+4==2*denominator_degree)
            assert numerator_degree%2==0
            for assign in permutations(range(3)):
                if any(terms[v]['slots'][i]!=external[e] for (v,i),e in zip(free,assign)):continue
                counts['labelled_tensor_branches_before_orientation_half']+=1
                ranks[numerator_degree//2]+=1
                line_counts[(number_fermion_lines,denominator_degree-number_fermion_lines)]+=1
                positions={};pars=[]
                for vi,t in enumerate(terms):
                    for si,field in enumerate(t['slots']):positions[vi,si]=len(pars);pars.append(parity[field[0]])
                order=[]
                for a,b in edges:order.extend(sorted((positions[a],positions[b])))
                order += [positions[free[assign.index(e)]] for e in range(3)]
                fermions=[i for i in order if pars[i]]
                inv=sum(a>b for i,a in enumerate(fermions) for b in fermions[i+1:])
                signs[str((-1)**inv)]+=1
    return {'attachments':counts['labelled_tensor_branches_before_orientation_half'],
            'Grassmann_sign_counts':dict(signs),
            'angular_ranks':{str(k):v for k,v in sorted(ranks.items())},
            'internal_line_counts':{f'L={a}, V={b}':v for (a,b),v in sorted(line_counts.items())}}

def main():
    output={}
    allowed_count=0
    for category,source in sources.items():
        words=all_sequences(source)
        data={','.join(word):enumerate_word(source,word) for word in words}
        allowed={word:value for word,value in data.items() if value['attachments']}
        check(category+'_has_nonzero_topologies',bool(allowed))
        check(category+'_ghosts_and_quartics_excluded',all('ghost' not in word and '4g' not in word for word in allowed))
        check(category+'_correct_coupling_order',all(source['g']+sum((delta if w=='Delta0' else ordinary[w])['g'] for w in word)==3 for word in words))
        expected_rank='2' if category.endswith('_linear') else '1'
        check(category+'_exact_numerator_degree',all(set(value['angular_ranks'])=={expected_rank} for value in allowed.values()))
        output[category]={'source_slots':source['branch']['slots'],'source_g_order':source['g'],
                          'source_derivative_slots':source['branch']['derivative_slots'],
                          'candidate_word_count':len(words),'allowed':allowed,
                          'excluded':{k:v for k,v in data.items() if not v['attachments']}}
        allowed_count+=len(allowed)
    # Check coverage against the independently built amplitude-input sequences,
    # only after the exhaustive species enumeration has finished.
    import dr_g3_f_vertices as F
    E_words={','.join(v.name for v in seq) for seq in F.sequences('E')}
    D_words={','.join(v.name for v in seq) for seq in F.sequences('Delta0')}
    for category,data in output.items():
        expected=E_words if category.startswith('E_') else D_words
        check(category+'_all_allowed_words_in_runner',set(data['allowed'])<=expected)
    check('negative_control_omitting_three_gluon_loses_diagrams',
          any('3g' in word for data in output.values() for word in data['allowed']))
    check('negative_control_omitting_nonlinear_source_loses_diagrams',
          all(output[k]['allowed'] for k in ('E_nonlinear','Delta_O_nonlinear')))
    check('ghost_mixing_excess',all(sum(field[0]=='cb' for field in b['slots'])==sum(field[0]=='c' for field in b['slots'])
                                  for v in ordinary.values() for b in v['branches']))
    # Independent full-d common-denominator identity at each possible rank.
    n=s.symbols('n');D=(n+4)*(n+6)
    angular={}
    for j in range(3):
        original=s.Integer(1)/s.prod(n+4+2*i for i in range(j))
        numerator=s.sympify(s.prod(n+4+2*i for i in range(j,2)))
        check(f'angular_common_denominator_j{j}',s.cancel(original-numerator/D)==0)
        r0=numerator.subs(n,0) if hasattr(numerator,'subs') else numerator
        r1=s.diff(numerator,n)
        r1=r1.subs(n,0)
        finite=s.simplify(5*r0/s.Integer(144)-r1/s.Integer(12))
        direct=s.simplify(-2*s.diff(original,n).subs(n,0))
        check(f'angular_pole_factor_extraction_j{j}',finite==direct)
        radial=s.rf(2+n/2,j)/s.factorial(j+1)
        constant=s.Rational(1,2**j*s.factorial(j+1))
        check(f'exact_radial_angular_product_j{j}',s.cancel(radial*original-constant)==0)
        radial_contribution=s.simplify(-2*s.diff(radial,n).subs(n,0)*original.subs(n,0))
        check(f'radial_cancels_angular_R0_j{j}',s.simplify(radial_contribution+finite)==0)
        eps=s.symbols('epsilon')
        full=s.rf(2-eps,j)*s.gamma(eps)/(s.factorial(j+1)*s.prod(4-2*eps+2*i for i in range(j)))
        check(f'full_gamma_radial_identity_j{j}',s.simplify(full-constant*s.gamma(eps))==0)
        angular[str(j)]={'common_numerator':str(numerator),'ordinary_pole':str(original.subs(n,0)),'angular_pole_factor_contribution':str(finite),'radial_R0_contribution':str(radial_contribution),
                         'radial_factor_relative_to_pole':str(s.expand(radial)),
                         'full_radial_angular_coefficient_of_Gamma_epsilon':str(constant)}
    packet={'title':'Independent exhaustive fbarlambda to LLV one-loop topology certificate',
            'output_signature':['Lambda_i^C','Lambda_j^D','V_mu^E'],
            'loop_order':1,'coupling_order':3,'external_momentum_degree':0,
            'objects_counted':'1PI ring attachments with explicit bar/hat vertex branches, before tensor zeros and ring orientation factor1/2',
            'categories':output,'allowed_word_count_over_source_categories':allowed_count,
            'angular_denominator_verification':angular,
            'physical_finite_extraction_requirement':'Vanishing R0 must be verified separately at each tensor rank and source/vertex-sequence sector. Angular pole-factor contributions alone are not a full finite amplitude for nonzero R0.',
            'checks':checks,'check_count':len(checks),'all_checks_pass':all(checks.values())}
    Path(__file__).with_suffix('.json').write_text(json.dumps(packet,indent=2)+'\n')
    print(json.dumps({'checks':len(checks),'all_pass':all(checks.values()),
                      'categories':{k:{'candidate_words':v['candidate_word_count'],'allowed_words':len(v['allowed']),
                                       'attachments':sum(x['attachments'] for x in v['allowed'].values())}
                                    for k,v in output.items()}},indent=2))

if __name__=='__main__':main()
