#!/usr/bin/env python3
"""Literal original one-loop c/Psi/Psi breaking, with open Majorana rows.

Every angular contraction is in the formal split Clifford algebra.  The
one/three-hat matrix checks are independent controls, not dimensional fits.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'stage30'))
sys.path.insert(0, str(ROOT / 'stage28'))
import q1_gauge_matter_source as ORIGINAL
import recovery_clifford as CLIFFORD

N = sp.Symbol('number_of_hat_directions')
FAMILIES = {
    'linear_two_vector': (('c','M','M'), ('M','V','M'), ('M','V','M')),
    'linear_vector_ghost': (('c','M','M'), ('M','V','M'), ('cb','V','c')),
    'nonlinear_vector': (('c','V','M','M'), ('M','V','M')),
    'nonlinear_ghost': (('c','V','M','M'), ('cb','V','c')),
}


def pairings(values):
    if not values:
        yield (); return
    for j in range(1, len(values)):
        for tail in pairings(values[1:j] + values[j+1:]):
            yield ((values[0], values[j]),) + tail


def momenta(vertices, row):
    fields = {(v,j): f for v,vs in enumerate(vertices) for j,f in enumerate(vs)}
    fermions = sorted(s for s in row['external_slots'] if fields[s] == 'M')
    answer = {fermions[0]: (0,1,0), fermions[1]: (0,-1,-1)}
    ghost = next(s for s in row['external_slots'] if fields[s] == 'c')
    answer[ghost] = (0,0,1)
    edges = row['internal_pairs']
    a,b = edges[0]
    answer[a] = (1,0,0); answer[b] = (-1,0,0)
    while len(answer) != len(fields):
        old = len(answer)
        for v,vs in enumerate(vertices):
            missing = [(v,j) for j in range(len(vs)) if (v,j) not in answer]
            if len(missing) == 1:
                answer[missing[0]] = tuple(-sum(answer.get((v,j),(0,0,0))[u]
                    for j in range(len(vs))) for u in range(3))
        for a,b in edges:
            if a in answer and b not in answer: answer[b] = tuple(-x for x in answer[a])
            if b in answer and a not in answer: answer[a] = tuple(-x for x in answer[b])
        assert len(answer) > old
    assert all(tuple(sum(answer[(v,j)][u] for j in range(len(vs))) for u in range(3)) == (0,0,0)
               for v,vs in enumerate(vertices))
    return fields, fermions, answer


def wick_sign(fields, row):
    odd = [s for s in fields if fields[s] in ('M','c','cb')]
    positions = {s:j for j,s in enumerate(odd)}
    order = [positions[s] for pair in row['internal_pairs'] for s in pair
             if fields[s] in ('M','c','cb')]
    outside = sorted((s for s in row['external_slots'] if fields[s] in ('M','c','cb')),
                     key=lambda s:(fields[s] != 'c',s))
    order += [positions[s] for s in outside]
    assert sorted(order) == list(range(len(order)))
    return (-1)**sum(a>b for j,a in enumerate(order) for b in order[j+1:])


def transpose_vertex(term):
    coefficient, word, colour, factors = term
    # C^T=-C; gamma^T C=-C gamma; gamma5^T C=C gamma5.
    coefficient *= -(-1)**sum(x != '5' for x in word)
    coefficient *= (-1)**sum(x[0] == 'V' for x in colour)
    return coefficient, tuple(reversed(word)), tuple(reversed(colour)), factors


def concatenate(a,b):
    return a[0]*b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3]


@lru_cache(None)
def contract_word(word, metrics, domains):
    domains = dict(domains)
    parity=0; sign=1; ordinary=[]
    for label in word:
        if label == '5': parity ^= 1
        else:
            if parity and domains[label] == 'bar': sign = -sign
            ordinary.append(label)
    result=0
    for (edges, blade), coefficient in CLIFFORD.expand_word(tuple(ordinary)).items():
        labels=set(ordinary)|{x for edge in metrics for x in edge}
        parent={x:x for x in labels}
        def find(x):
            while parent[x] != x:
                parent[x]=parent[parent[x]];x=parent[x]
            return x
        for a,b in edges + metrics:
            a,b=find(a),find(b)
            if a != b: parent[b]=a
        groups=defaultdict(set)
        for label in labels: groups[find(label)].add(label)
        if any(len({domains[x] for x in group})>1 for group in groups.values()): continue
        reduced=tuple(find(x) for x in blade)
        if len(reduced)!=len(set(reduced)): continue
        assert len(reduced)==1 and 'e' in groups[reduced[0]], (word,metrics,blade,groups)
        value=sp.Rational(coefficient.numerator,coefficient.denominator)*sign
        for group in groups.values():
            if 'e' not in group: value *= 4 if domains[next(iter(group))]=='bar' else N
        result += value
    return sp.expand(result), parity


def angular(term, domains, numerator_edges, denominator_power):
    coefficient,word,colour,factors=term
    labels=tuple(label for label,_ in factors)+tuple(numerator_edges)
    if len(labels)%2: return {}
    radial={0:1,2:sp.Rational(1,4),4:sp.Rational(1,24)}[len(labels)]
    assert denominator_power == 2+len(labels)//2
    result=defaultdict(lambda:0)
    for metrics in pairings(labels):
        value,parity=contract_word(word,tuple(sorted(metrics)),tuple(sorted(domains.items())))
        result[(colour,parity)] += coefficient*radial*value
    return dict(result)


def local_taylor(term, domains, edge_momenta, integrate=angular):
    result=defaultdict(lambda:0)
    coefficient,word,colour,factors=term
    for direction in (1,2):
        name='p' if direction==1 else 'q'
        for j,(label,momentum) in enumerate(factors):
            if not momentum[direction] or domains[label]!='bar':continue
            base=coefficient*momentum[direction]
            retained=[]
            for k,(other,mom) in enumerate(factors):
                if k!=j: base*=mom[0];retained.append((other,mom))
            if not base:continue
            replacement=tuple('e' if x==label else x for x in word)
            # A ghost numerator shares the gauge Lorentz label with its
            # neighbouring vertex. Its external momentum fixes that label.
            newdomains={**domains,'e':'bar'}
            for key,value in integrate((base,replacement,colour,tuple(retained)),newdomains,(),len(edge_momenta)).items():
                result[(name,)+key]+=value
        base=coefficient
        for _,mom in factors:base*=mom[0]
        coefficient_shift=-2*sum(mom[0]*mom[direction] for mom in edge_momenta)
        if base and coefficient_shift:
            for key,value in integrate((base*coefficient_shift,word,colour,factors),{**domains,'e':'bar'},('e',),len(edge_momenta)+1).items():
                result[(name,)+key]+=value
    return dict(result)


def graph_terms(family, row):
    vertices=FAMILIES[family]
    fields,fermions,routing=momenta(vertices,row)
    ghost_internal='ghost' in family
    ghost_colour='C' if ghost_internal else 'A'
    vertex_edges={};propagator_edges={};label_kinds={};scalar=[]
    nonlin=family.startswith('nonlinear')
    if nonlin:
        label_kinds['m']='hat'
        vertex_edges[((0,2),(0,3))]=[
            (sp.Rational(1,2),('m',),(('A','B'),('A',ghost_colour)),()),
            (-sp.Rational(1,2),('m',),(('A',ghost_colour),('A','B')),()),
            (-sp.Rational(1,2),('m','5'),(('A',ghost_colour),('V','B')),()),
            (-sp.Rational(1,2),('m','5'),(('V','B'),('A',ghost_colour)),()),
        ]
    else:
        label_kinds['h']='hat'
        vertex_edges[((0,1),(0,2))]=[(-sp.I,('h','5'),(('A',ghost_colour),),(('h',routing[(0,2)]),))]
    for v,vs in enumerate(vertices[1:],1):
        if vs==('M','V','M'):
            label_kinds.setdefault('m','full')
            vertex_edges[((v,0),(v,2))]=[
                (sp.Rational(1,2),('m',),(('V','B'),),()),
                (sp.Rational(1,2),('m','5'),(('A','B'),),())
            ]
        if vs==('cb','V','c'):
            label_kinds.setdefault('m','full')
            scalar.append(('m',routing[(v,0)]))
    phase=wick_sign(fields,row)
    if family=='linear_two_vector': phase*=sp.Rational(1,2)
    if ghost_internal:
        phase*=-sp.I
        ghostedge=next(edge for edge in row['internal_pairs'] if {fields[s] for s in edge}=={'c','cb'})
        phase*=1 if fields[ghostedge[0]]=='c' else -1
    for j,(a,b) in enumerate(row['internal_pairs']):
        if fields[a]=='M':
            label='k'+str(j);label_kinds[label]='full'
            propagator_edges[(a,b)]=[(-sp.I,(label,),(),((label,routing[a]),))]
    edges={**vertex_edges,**propagator_edges}
    current=fermions[0];end=fermions[1];path=[];used=set()
    while current!=end:
        edge=next(edge for edge in edges if current in edge and edge not in used)
        used.add(edge)
        reverse=current==edge[1]
        pieces=edges[edge]
        if reverse and edge in vertex_edges:pieces=[transpose_vertex(t) for t in pieces]
        path.append(pieces)
        current=edge[0] if reverse else edge[1]
    for domains_values in product(('bar','hat'),repeat=sum(k=='full' for k in label_kinds.values())):
        domains={};it=iter(domains_values)
        for label,kind in label_kinds.items():domains[label]=next(it) if kind=='full' else kind
        for choices in product(*path):
            # A hatted original vector vertex contains only rho^V.
            if domains['m']=='hat' and any(len(t[2])==1 and t[2][0]==('A','B')
                    and 'm' in t[1] and '5' in t[1] for t in choices):continue
            term=(phase,(),(),tuple(scalar))
            for piece in choices:term=concatenate(term,piece)
            yield term,domains,[routing[a] for a,b in row['internal_pairs']]


def calculate():
    allrows={}; totals={}
    for family,vertices in FAMILIES.items():
        rows=list(ORIGINAL.cycles(vertices,('c','M','M')))
        total=defaultdict(lambda:0); audit=[]
        for row in rows:
            result=defaultdict(lambda:0)
            for term,domains,edge_momenta in graph_terms(family,row):
                for key,value in local_taylor(term,domains,edge_momenta).items():result[key]+=value
            audit.append({'external_slots':row['external_slots'],'internal_pairs':row['internal_pairs'],
                          'wick_sign':wick_sign(momenta(vertices,row)[0],row),
                          'full_continued_routed_kernel':[
                              {'coefficient':str(term[0]),'open_gamma_word':term[1],
                               'ordered_flavour_word':term[2],
                               'numerator_momentum_components':term[3],
                               'barred_or_hatted_domains':domains,
                               'denominator_momenta':edges}
                              for term,domains,edges in graph_terms(family,row)],
                          'kernel_convention':'Every momentum triple denotes a*k+b*p+c*q. Multiply the open word on its left by C_d. Each denominator is the full continued square. Each numerator component keeps the indicated full external hatted components. Ghost families carry the original F_CBA; the ordinary action coefficient has not yet been Majorana-amputated.'})
            for key,value in result.items():total[key]+=value
        totals[family]={k:sp.expand(v) for k,v in total.items() if sp.expand(v)!=0}
        allrows[family]=audit
    return totals,allrows


def amputate(total):
    """Differentiate both original odd fields; keep their momentum order."""
    result=defaultdict(lambda:0)
    for (momentum,word,parity),value in total.items():
        result[(momentum,word,parity)]+=value
        transpose=(-1)**(parity+sum(kind=='V' for kind,_ in word))
        reverse=tuple(reversed(word))
        if momentum=='p':
            result[('p',reverse,parity)]+=transpose*value
            result[('q',reverse,parity)]+=transpose*value
        else:result[('q',reverse,parity)]-=transpose*value
    return {k:sp.expand(v) for k,v in result.items() if sp.expand(v)!=0}


def eliminate_structure_constants(total):
    """Use [rho_B,rho_A]=F_CBA rho_C with every order retained."""
    result=defaultdict(lambda:0)
    replacements={
        'V': [(1,(('V','B'),('V','A'))),(-1,(('V','A'),('V','B'))),
              (1,(('A','B'),('A','A'))),(-1,(('A','A'),('A','B')))],
        'A': [(1,(('V','B'),('A','A'))),(-1,(('A','A'),('V','B'))),
              (1,(('A','B'),('V','A'))),(-1,(('V','A'),('A','B')))],
    }
    for (momentum,word,parity),value in total.items():
        positions=[j for j,(_,label) in enumerate(word) if label=='C']
        assert len(positions)<=1
        if not positions:result[(momentum,word,parity)]+=value;continue
        j=positions[0]
        for sign,middle in replacements[word[j][0]]:
            result[(momentum,word[:j]+middle+word[j+1:],parity)]+=sign*value
    return {k:sp.expand(v) for k,v in result.items() if sp.expand(v)!=0}


def counterterms():
    import q1_gauge_matter_interacting_ward as INTERACTING
    n,matter,three=INTERACTING.original_vertex_polynomials()
    kinetic=defaultdict(lambda:0);vertex=defaultdict(lambda:0);generator=defaultdict(lambda:0)
    for a in (0,1):
        for b,c in ((0,1),(1,0),(1,1)):
            left=(('A' if a else 'V','A'),('A' if b else 'V','B'),('A' if c else 'V','B'))
            right=left[1:]+left[:1];parity=(a+b+c)%2
            kinetic[('p',left,parity)]-=sp.I
            kinetic[('p',right,parity)]+=sp.I
            kinetic[('q',left,parity)]-=sp.I
    for polynomials,labels,structure_sign in ((matter,('B','A','B'),1),(three,('B','C'),-1)):
        for bits,actual in polynomials['ordinary'].items():
            common=((n+2)**2 if len(bits)==3 else -4*(n+3))*(-1)**sum(bits)
            difference=sp.diff(actual-common,n).subs(n,0)
            word=tuple(('A' if bit else 'V',label) for bit,label in zip(bits,labels))
            vertex[('q',word,sum(bits)%2)]+=-sp.I*structure_sign*difference*(-1)**sum(bits)/2
    for bit in (0,1):
        # +g^3/(32 pi^2) c F_CBA (G_C gamma5 A_B Psi) Psi-antifield.
        word=(('A' if bit else 'V','C'),('A','B'));parity=1-bit
        generator[('p',word,parity)]-=sp.I/2
        generator[('q',tuple(reversed(word)),parity)]-=sp.I/2
        generator[('p',tuple(reversed(word)),parity)]-=sp.I/2
    return {'kinetic':dict(kinetic),'vertex':dict(vertex),'generator':dict(generator)}


def restored_difference(totals):
    pieces={}
    for family,total in totals.items():
        finite={k:-2*sp.diff(value,N).subs(N,0) for k,value in total.items()}
        pieces[family]=eliminate_structure_constants(amputate(finite))
    for name,total in counterterms().items():pieces[name]=eliminate_structure_constants(total)
    summed=defaultdict(lambda:0)
    for total in pieces.values():
        for key,value in total.items():summed[key]+=value
    return {k:sp.expand(v) for k,v in summed.items() if sp.expand(v)!=0},pieces


def universal_zero(difference):
    relations=[]
    for x,y in product(('A','V'),repeat=2):
        relation=eliminate_structure_constants({('p',((x,'C'),(y,'B')),0):1,
                                               ('p',((x,'B'),(y,'C')),0):1})
        relations.append({k[1]:v for k,v in relation.items()})
    words=sorted({word for relation in relations for word in relation}|{k[1] for k in difference})
    matrix=sp.Matrix([[relation.get(word,0) for relation in relations] for word in words])
    result={}
    for momentum in ('p','q'):
        column=sp.Matrix([sum(v for k,v in difference.items() if k[0]==momentum and k[1]==word)
                          for word in words])
        coefficients,parameters=matrix.gauss_jordan_solve(column)
        assert parameters.rows==0
        assert matrix*coefficients==column
        result[momentum]=[str(value) for value in coefficients]
    assert result=={'p':['I/3','I/2','I/2','0'],'q':['7*I/6','I','I','0']}
    return result


def complete_census():
    vertices={'gaugino_vector':('L','V','L'),'three_vector':('V','V','V'),
              'ghost_vector':('cb','V','c'),'matter_vector':('M','V','M'),
              'scalar_vector':('Pb','V','P'),'holomorphic_gauge_yukawa':('M','L','Pb'),
              'antiholomorphic_gauge_yukawa':('M','L','P'),'D_scalar':('Pb','D','P')}
    triples={a+'/'+b:list(ORIGINAL.cycles((('c','M','M'),va,vb),('c','M','M')))
             for a,va in vertices.items() for b,vb in vertices.items()}
    doubles={a:list(ORIGINAL.cycles((('c','V','M','M'),v),('c','M','M')))
             for a,v in vertices.items()}
    nonempty_triples={a:len(rows) for a,rows in triples.items() if rows}
    nonempty_doubles={a:len(rows) for a,rows in doubles.items() if rows}
    assert nonempty_triples=={'ghost_vector/matter_vector':4,'matter_vector/ghost_vector':4,
                             'matter_vector/matter_vector':8}
    assert nonempty_doubles=={'ghost_vector':1,'matter_vector':4}
    quartics={a:list(ORIGINAL.cycles((('c','M','M'),v),('c','M','M')))
              for a,v in {'four_vector':('V','V','V','V'),
                          'scalar_two_vector':('Pb','V','V','P')}.items()}
    assert all(not rows for rows in quartics.values())
    return {'ordered_cubic_pools':64,'nonempty_ordered_cubic_pools':nonempty_triples,
            'nonlinear_pools':8,'nonempty_nonlinear_pools':nonempty_doubles,
            'quartic_pools':2,'quartic_rows':quartics,
            'unordered_original_families':[8,4,4,1],
            'ordinary_tadpole_scope':'Self-contractions are scaleless massless tadpoles; the nonabelian adjoint colour contraction also vanishes. They are not part of a nonzero local pole.'}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--check',action='store_true');args=parser.parse_args()
    totals,rows=calculate()
    difference,pieces=restored_difference(totals)
    relations=universal_zero(difference)
    data={'schema':'stage31-nonabelian-gauge-Ward-v1','original_graphs':rows,
          'census':complete_census(),
          'scope':'The complete one-loop g^3 antifield-free c/Psi/Psi gauge breaking at W=0, for arbitrary representations and nonexceptional barred external momenta; both external Majorana indices remain open. Full unexpanded continued routed kernels are defined by graph_terms. Other Ward blocks and physical Q1-Q3 are not certified.',
          'external_momenta':'c(q), Psi(p), Psi(-p-q), with p on the first displayed Majorana field',
          'counterterm_variation_order':'kinetic: +g[T_A^T K(p+q)+K(p)T_A]; generator: -1/2[M_A^T K0(p+q)+K0(p)M_A]; vector: +i q_alpha vertex_alpha',
          'exact_zero_relations':relations,
          'relation_order':['AA','AV','VA','VV'],
          'relation':'sum_BC F_CBA(X_C Y_B+X_B Y_C)=0 by B/C relabeling and antisymmetry',
          'all_pass':True,
          'angular':{family:[{'momentum':k[0],'ordered_colour':k[1],'gamma5_power':k[2],
                             'Gamma_epsilon_coefficient':str(value),
                             'finite_coefficient':str(-2*sp.diff(value,N).subs(N,0)),
                             'pole_coefficient':str(value.subs(N,0))}
                            for k,value in sorted(total.items())] for family,total in totals.items()}}
    target=Path(__file__).with_suffix('.json');text=json.dumps(data,indent=2,sort_keys=True)+'\n'
    if args.check: assert target.read_text()==text
    else: target.write_text(text)
    print(json.dumps({'all_pass':True,'original_families':[len(rows[x]) for x in FAMILIES],
                      'finite_open_Ward_sum':'0','universal_relation_proof':relations}))


if __name__=='__main__':main()
