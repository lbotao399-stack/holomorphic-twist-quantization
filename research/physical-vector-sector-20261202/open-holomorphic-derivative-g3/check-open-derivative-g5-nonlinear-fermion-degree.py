#!/usr/bin/env python3
"""Independent color-blind power count for the logarithmic nonlinear fermion packets."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
from itertools import combinations, permutations, product

H=Path(__file__).resolve().parent
A=SourceFileLoader('nonlinear_degree_census',str(H/'replay-open-derivative-g5-nonlinear-incoming.py')).load_module()
M=A.M
def degree(t):return len(t.mom_slots)+len(t.hat_mom)

def typed_run(engine,src,seq,ext,order):
    """Orient the cycle and assign external legs only after passing a species prefix check."""
    ext=tuple(ext)
    fields=tuple(sorted({f for f,_,_ in ext}))
    ix={f:i for i,f in enumerate(fields)}
    groups=tuple(tuple(e for e,(f,_,_) in enumerate(ext) if f==name) for name in fields)
    cap=tuple(map(len,groups))
    n=len(seq)+1
    assert n>=2
    budget=order-sum(v.order for v in seq)
    res=defaultdict(lambda:defaultdict(dict))
    def choices(v):
        for t in v.terms:
            for a,b in permutations(range(len(t.slots)),2):
                outs=tuple((j,ix[s.f]) for j,s in enumerate(t.slots) if j not in (a,b)
                           and s.f in ix and not s.hat)
                if len(outs)!=len(t.slots)-2:continue
                counts=Counter(i for j,i in outs)
                if any(counts[i]>cap[i] for i in counts):continue
                yield t,a,b,outs,tuple(counts[i] for i in range(len(cap)))
    prepared=tuple(tuple(choices(v)) for v in (src,*seq))
    orders=tuple(product(*(tuple(permutations(q)) for q in groups)))
    def go(ts,path,lines,slot,counts,g,tail):
        k=len(ts)
        if k==n:
            if counts!=cap or g!=budget or not M.B.can_line(tail,ts[0].slots[path[0][1]]):return
            ll=lines+(((n-1,path[-1][1]),(0,path[0][1])),)
            for ps in orders:
                pp=tuple(map(iter,ps))
                assign={(u,j):next(pp[i]) for u,j,i in slot}
                engine.evaluate(ts,path,ll,assign,ext,res)
            return
        previous=path[-1][0 if k==1 else 1]
        for t,a,b,o,c in prepared[k]:
            s=tuple(x+y for x,y in zip(counts,c))
            if any(x>y for x,y in zip(s,cap)) or g+t.order>budget:continue
            if not M.B.can_line(tail,t.slots[a]):continue
            go(ts+(t,),path+((a,b),),lines+(((k-1,previous),(k,a)),),
               slot+tuple((k,j,i) for j,i in o),s,g+t.order,t.slots[b])
    for t,a,b,o,c in prepared[0]:
        go((t,),((a,b),),(),tuple((0,j,i) for j,i in o),c,t.order,t.slots[a])
    return res

class DegreeCensus:
    def __init__(self):self.hist=Counter();self.soft=Counter()
    def evaluate(self,terms,legs,lines,assign,ext,results):
        n=len(lines)
        assert n==len(terms)
        l=[(terms[v].slots[j].f,terms[w].slots[k].f) for (v,j),(w,k) in lines]
        assert all((a=='L')==(b=='L') for a,b in l)
        rank=sum(a=='L' for a,b in l)+sum((v,j) not in assign for v,t in enumerate(terms)
                      for j in (*t.mom_slots,*(k for k,_ in t.hat_mom)))
        self.hist[n,2*n-4-rank]+=1
        # Denominator j is the oriented edge just after vertex j,
        # with the source at vertex 0. Equal symbolic shifts cluster.
        by_shift=defaultdict(list)
        shift=0
        for v in range(n):
            for (k,_),j in assign.items():
                if k==v and v:shift|=1<<j
            by_shift[shift].append(v)
        for vs in by_shift.values():
            if len(vs)==1:continue
            vertex_indices=vs[1:]
            assert len(vs)<=3
            # Every vertex between equal shifts is either the valence-two
            # source or the valence-two Majorana--antighost mixing.
            # Since the source defines the cut, an interior cluster
            # cannot cross vertex 0. No source contribution is needed.
            assert all(len(terms[v].slots)==2 and not any(k==v for k,j in assign) for v in vertex_indices)
            guaranteed=sum(degree(terms[v]) for v in vertex_indices)
            # For each repeated cluster, both adjacent propagators
            # have the same soft momentum. Each Majorana line adds one
            # soft power in its numerator.
            edges=[lines[v] for v in vs]
            guaranteed+=sum(terms[i].slots[j].f=='L' for (i,j),_ in edges)
            assert 4-2*len(vs)+guaranteed>0
            self.soft[len(vs),guaranteed]+=1

def certify(order,channel):
    counts=Counter()
    soft=Counter()
    words=[]
    for family,src,seq,ext in A.four_census(order=order):
        if family!=channel:continue
        assert sum(p.order for p in seq)+src.terms[0].order==order
        g=src.terms[0].order
        assert all(t.order==g and degree(t)<=3-g and all(v.f=='V' for v in t.slots) for t in src.terms)
        nL=1 if channel=='vector-antifield' else 2
        assert sorted(f for f,_,_ in ext)==sorted((['L','Vd'] if nL==1 else ['L','L'])+['V']*(order-2))
        vertices=[(v.order,{tuple(sorted(s.f for s in t.slots)) for t in v.terms},
                   max(map(degree,v.terms))) for v in seq]
        n=len(seq)+1
        l_numerator=(sum(a.count('L') for _,variants,_ in vertices for a in [next(iter(variants))])-nL)//2
        assert all(len({t.count('L') for t in variants})==1 for _,variants,_ in vertices)
        rank_bound=3-g+sum(k for _,_,k in vertices)+l_numerator
        margin=2*n-4-rank_bound
        assert margin==order-(3 if nL==1 else 4)
        d=DegreeCensus()
        typed_run(d,src,seq,ext,order)
        assert all(q>=margin for _,q in d.hist)
        counts.update(d.hist)
        soft.update(d.soft)
        words.append([src.name,[v.name for v in seq],margin,[[r,q,c] for (r,q),c in sorted(d.hist.items())]])
    return {'ordered_words':len(words),'rank_deficit_histogram':[[r,q,c] for (r,q),c in sorted(counts.items())],
            'word_records':words,'repeated_shift_soft_degree_histogram':[[r,q,c] for (r,q),c in sorted(soft.items())],'possible_UV_sites':sum(c for (_,q),c in counts.items() if q<=0)}

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    results={'vector-antifield-triple':certify(3,'vector-antifield'),
             'two-gluino-pair':certify(4,'gluino-pair')}
    mom,_,_=A.E.M.V.R.settings(5)
    assert all(sum(int(x)**2 for x in mom[list(t)].sum(axis=0))>0
               for n in range(1,6) for t in combinations(range(5),n))
    assert not results['two-gluino-pair']['repeated_shift_soft_degree_histogram']
    a.output.write_text(json.dumps({'scope':'One-loop quartic exterior vector antifield triple (effective order 3) and two-gluino pair (effective order 4). Only the logarithmic numerator can contribute to the UV pole.',
        'results':results},indent=1)+'\n')
    print({n:(r['ordered_words'],r['rank_deficit_histogram'],r['possible_UV_sites']) for n,r in results.items()},flush=True)
if __name__=='__main__':main()
