#!/usr/bin/env python3
"""Verify two independently Wick-contracted nonpalindromic box packets."""
import json
from pathlib import Path
import sys
from covariant_bb_g3_quadratic_source_box import compare, relabel, rowsym

def run(f,g):
    x,y=(json.loads(Path(p).read_text()) for p in (f,g))
    rev=(2,1,0)
    n=0
    for a,b in [('ordinary','ordinary')]+[(f'mark{j}',f'mark{5-j}') for j in range(1,5)]:
        R,S=x['raw']['numerators'][a],y['raw']['numerators'][b]
        compare(relabel(R,rev,True),rowsym(S))
        n+=max(len(R),len(S))
    compare(relabel(x['ordinary'],rev),rowsym(y['ordinary']))
    n+=max(len(x['ordinary']),len(y['ordinary']))
    for k in ('finite','power'):
        for j in range(1,5):
            R,S=x['marked'][k][str(j)],y['marked'][k][str(5-j)]
            compare(relabel(R,rev),rowsym(S))
            n+=max(len(R),len(S))
    assert n
    print('Nonzero raw/integrated reflection comparisons:',n)

if __name__=='__main__':
    run(*sys.argv[1:])
