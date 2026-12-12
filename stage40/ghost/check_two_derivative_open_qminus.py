#!/usr/bin/env python3
"""Test the classical variation of the open-color bare mixed polynomial in the free Lie algebra."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import permutations
from math import factorial
from pathlib import Path
import json
import sympy as S

def associative_words(key):
    tensors,deltas=json.loads(key)
    assert not deltas
    graph=defaultdict(list)
    for j,vs in enumerate(tensors):
        for name in vs:
            graph[name].append(j)
    used=set()
    def tree(out, parent):
        candidates=[i for i in graph[out] if i!=parent]
        if not candidates:
            assert len(out)==1 and out in 'BCDEF'
            return {(out,):1}
        assert len(candidates)==1
        i,=candidates
        assert i not in used
        used.add(i)
        f=tensors[i]
        j=f.index(out)
        left,right=(tree(f[(j+k)%3],i) for k in (1,2))
        data=defaultdict(int)
        for p,c in left.items():
            for q,d in right.items():
                data[p+q]+=c*d
                data[q+p]-=c*d
        return dict(data)
    word=tree('A',None)
    assert len(used)==len(tensors)
    return word

def contribution(tensors,n,perm,pick):
    signs=(-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
    old=[0,1,pick]
    place=dict(zip(old,perm))
    if n==4:
        other=next(j for j in (2,3) if j!=pick)
        place[other]=3
    colors={chr(67+j):chr(67+k) for j,k in place.items()}
    fields={}
    for j,k in place.items():
        for i in range(2):
            sym='Lb' if j<2 else 'Vp'
            dst='Lb' if k<3 else 'Vp'
            fields[S.Symbol(f'{sym}{j}_{i}')]=S.Symbol(f'{dst}{k}_{i}')
            fields[S.Symbol(f'pp{j}_{i}')]=S.Symbol(f'pp{k}_{i}')
    out=defaultdict(lambda:S.S.Zero)
    for color,expr in tensors:
        # -2 from Q_-; divide by the input vector factorial when
        # returning the sum over which vector was varied.
        w=-S.Rational(2*signs,factorial(n-2))
        expr=expr.xreplace(fields)*w
        for k,v in color.items():
            out[tuple(colors.get(e,e) for e in k)]+=v*expr
    return out

def check(raw,n):
    data=json.loads(raw)
    tensors={}
    for key,(pole,finite) in data['physical_projected_sum'].items():
        assert pole=='0'
        words=associative_words(key)
        # Tuple-of-items permits each graph independently even if another
        # graph has the same expansion.
        tensors[tuple(sorted(words.items()))]=tensors.get(tuple(sorted(words.items())),0)+S.sympify(finite)
    p=[(dict(k),v) for k,v in tensors.items()]
    actual=defaultdict(lambda:S.S.Zero)
    negative=defaultdict(lambda:S.S.Zero)
    for pick in range(2,n):
        for perm in permutations(range(3)):
            for key,val in contribution(p,n,perm,pick).items():
                actual[key]+=val
                if (pick,perm)!=(2,(0,1,2)):
                    negative[key]+=val
    mismatch={k:str(S.expand(v)) for k,v in actual.items() if S.expand(v)}
    assert not mismatch,(n,list(mismatch.items())[:1])
    count=sum(bool(S.expand(v)) for v in negative.values())
    assert count>0
    return {'g_power':n,'open_tree_count':len(data['physical_projected_sum']),
            'associative_words_with_variation':len(actual),'nonzero_words':len(mismatch),
            'negative_control_nonzero_words':count}

def main():
    q=ArgumentParser(description=__doc__)
    for n in ('cubic','quartic','output'):
        q.add_argument(n,type=Path)
    a=q.parse_args()
    raw=[q.read_bytes() for q in (a.cubic,a.quartic)]
    out={'scope':'Open-color classical variation of the bare g^3,g^4 fixed pure dotted direction through the associative expansion of the color trees.',
         'source_sha256':[sha256(r).hexdigest() for r in raw],
         'checks':[check(r,g) for g,r in enumerate(raw,3)]}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)
if __name__=='__main__':
    main()
