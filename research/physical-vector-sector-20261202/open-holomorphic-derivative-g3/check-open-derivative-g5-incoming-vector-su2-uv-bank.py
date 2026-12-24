#!/usr/bin/env python3
"""Check each vector word's color factorization and evaluate the independent tree source."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n.replace('-','_'),str(H/(n+'.py'))).load_module()
V=load('replay-open-derivative-g5-ordinary-vector-hexagons')
T=load('replay-open-derivative-g3-ordinary-bulk')

def main():
    p=ArgumentParser()
    for n in ('lower','lower_reference','top','top_reference','basis','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    L,U,B=[json.loads(f.read_text()) for f in (a.lower,a.top,a.basis)]
    assert L['probes']==U['probes']==B['physical_rank7_probes']
    points=tuple(map(tuple,L['probes']))
    m,v,fixed=V.settings(5)
    ids=points.index(fixed)
    sub=tuple(map(tuple,L['words']))
    top=tuple(map(tuple,U['words']))
    assert len(sub)==27 and top==(('partial',0,'ccccc'),)
    words=(*sub,*top)
    d={(tuple(c),k,g,w):tuple(map(S.sympify,val)) for c,k,g,w,_,val in L['rows']+U['rows']}
    assert len(d)==len(points)*len(words)==420
    hist={(k,g,w):tuple(map(S.sympify,(p,h))) for _,k,g,w,raw,p,h,checks in json.loads(a.lower_reference.read_text())}
    last=json.loads(a.top_reference.read_text())
    hist[top[0]]=tuple(S.sympify(last[k]) for k in ('barred_pole','explicit_hat_finite'))
    assert len(hist)==28 and all(d[fixed,*q]==hist[q] for q in words)
    polynomials=[]
    src=T.N.G.P.F.relative_sources(False)
    for c in points:
        tree=T.tree(False,m,v,c[2:],('V',)*5,3,c[:2],src)
        assert tree['partial']==0,c
        polynomials.append(tree['connection'])
    if not polynomials[ids]:
        raise ValueError('The physical tree probe is unexpectedly zero.')
    normalized=[S.expand(x/polynomials[ids]) for x in polynomials]
    for c,x in zip(points,normalized):
        for q in words:
            for k in (0,1):
                assert S.expand(d[c,*q][k]-hist[q][k]*x)==0,(c,q,k,d[c,*q],x)
    exact=tuple(S.expand(-sum(hist[q][j] for q in words)/4) for j in (0,1))
    ratios=[S.expand(x/polynomials[ids]) for x in exact]
    reflections=[(q,(*q[:2],q[2][::-1])) for q in words if q<(*q[:2],q[2][::-1]) and (*q[:2],q[2][::-1]) in words]
    assert all(d[c,*q]==d[c,*r] for q,r in reflections for c in points)
    coeff=S.Matrix(B['inverse'])*S.Matrix(polynomials)
    assert S.Matrix(B['projection_matrix'])*coeff==S.Matrix(polynomials)
    out={'scope':'Ordinary incoming pure-vector channel only, exact SU(2) color at the fixed physical polarizations. Neither the whole incoming packet nor the Ward sum.',
         'word_count':len(words),'independently_evaluated_word_color_pairs':len(d),
         'fixed_color_scalar_archive_comparisons':2*len(words),
         'exact_word_pole_and_hat_tree_color_factorization_comparisons':2*len(d),
         'exact_reflected_color_comparisons':len(reflections)*len(points)*2,
         'historical_fixed_color_tree_signed_curvature_source':str(polynomials[ids]),
         'historical_literal_pole_then_explicit_hat_finite':list(map(str,exact)),
         'literal_total_over_signed_curvature_tree':list(map(str,ratios)),
         'tree_color_vector_signed_curvature_source':list(map(str,polynomials)),
         'tree_color_coefficients_in_rank6_basis_signed_curvature_source':list(map(str,coeff)),
         'independent_hist_lit_by_word':[[q,*[str(S.expand(-x/4)) for x in hist[q]]] for q in words],
         'source_sha256':{x.name:sha256(x.read_bytes()).hexdigest() for x in (a.lower,a.top,a.lower_reference,a.top_reference,a.basis)}}
    a.output.write_text(json.dumps(out,indent=1)+'\n')
    print({k:v for k,v in out.items() if not k.startswith(('independent_hist','tree_color_'))},flush=True)
if __name__=='__main__':main()
