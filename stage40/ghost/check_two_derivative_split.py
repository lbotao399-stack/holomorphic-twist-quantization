#!/usr/bin/env python3
"""Check the derivative-routing signs in actual bare Wick graph words."""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
import json
import re
from collections import defaultdict
import sympy as S
import graphs_two_derivatives as G

def source(d,q,channel):
    c=G.T.dletter(G.MD.ghost_c("A"),(d,)*q)
    f=(G.MD.E_f if channel=='operator' else G.MD.f_part)("B")
    out=G.MD.product(c,G.T.dletter(f,(d,)*(2-q)),"E" if channel=='operator' else "O")
    return G.MD.scaled(out,-1) if channel=='operator' else out

def combine(rows):
    out=defaultdict(lambda:S.S.Zero)
    for label,recs in rows.items():
        key=re.sub(r'd[01]s[0-9]+','',label)
        for c,z in recs.items():
            for n in ('pole','fin'):
                out[key,c,n]+=S.sympify(z[n])
    return dict(out)

def compare(expected,other,sign):
    p,q=map(combine,(expected,other))
    keys=p.keys()|q.keys()
    for k in keys:
        a,b=p.get(k,S.S.Zero),q.get(k,S.S.Zero)
        assert S.expand(sign*a-b)==0,(k,a,b,sign)
    return len(keys)

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('journal','out'):p.add_argument(n,type=Path)
    a=p.parse_args()
    bank={r[0]:r for _,r in map(json.loads,a.journal.read_text().splitlines())}
    tasks=G.tasks(0)
    # High vertex words, nonempty independently calculated baseline records.
    chosen=(333,1648,1677)
    rows=[]
    for j in chosen:
        channel,_,seq,sign=tasks[j]
        ref=bank[j][-1]; assert ref
        checks=[]
        for q in (1,2):
            v=G.graphs(source(0,q,channel),[seq],sign)
            checks.append(compare(ref,v,(-1)**q))
        rows.append([j,channel,[w.name for w in seq],checks])
        print(rows[-1],flush=True)
    a.out.write_text(json.dumps({'scope':'Independent routing comparison at degree zero, bare graph words only.',
        'expected_signs_for_derivatives_on_ghost_1_then_2':[-1,1],
        'rows':rows},indent=2)+'\n')
if __name__=='__main__':
    main()
