#!/usr/bin/env python3
"""Compare raw Taylor/simplex values to the independently reduced SU(2) UV tensor."""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

def main():
    p=ArgumentParser(description=__doc__)
    for a in ('raw','bank','out'):p.add_argument(a,type=Path)
    p.add_argument('--colors',nargs=7,type=int,required=True)
    p.add_argument('--family',choices=('rigid','gauge'),required=True)
    p.add_argument('--partial',action='store_true')
    a=p.parse_args()
    bank=json.loads(a.bank.read_text())
    idx=bank['probes'].index(a.colors)
    if a.partial:
        src=[r for _,r in map(json.loads,a.raw.read_text().splitlines())]
    else:
        d=json.loads(a.raw.read_text());src=d['rows']
        assert d['physical_colors']==a.colors and d['family']==a.family
    def k(w,p,n):return tuple(w),p,n
    expected={k(w,p,n):[S.sympify(v[idx]),S.sympify(h[idx])]
         for (fam,w,p,n),v,h in bank['rows'] if fam==a.family}
    verified={}
    for w,p,n,_,_,_,routes in src:
        key=k(w,p,n)
        assert key not in verified and key in expected
        val=[S.expand(sum(S.sympify(r[j]) for r in routes)) for j in (2,3)]
        assert val==expected[key],(key,val,expected[key])
        verified[key]=val
    if not a.partial:
        assert verified.keys()==expected.keys()
    a.out.write_text(json.dumps({'physical_colors':a.colors,'family':a.family,'complete':not a.partial,
        'exact_word_coordinate_comparisons':2*len(verified),
        'literal_sum_of_checked_word_pole_then_hat':[str(S.expand(-sum(z[i] for z in verified.values())/4)) for i in range(2)]},indent=2)+'\n')
    print(len(verified),len(expected),flush=True)

if __name__=='__main__':main()
