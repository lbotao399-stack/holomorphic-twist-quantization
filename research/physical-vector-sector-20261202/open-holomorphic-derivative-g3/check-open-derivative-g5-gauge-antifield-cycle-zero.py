#!/usr/bin/env python3
"""Check the species obstruction of the exterior gauge gaugino-antifield cycles."""
from argparse import ArgumentParser
from collections import Counter
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
W=load('replay-open-derivative-g5-nonlinear-incoming')
M=W.M
C=M.C

def slots(vertex):
    out=set()
    for t in vertex.terms:
        fs=tuple(s.f for s in t.slots)
        for i,j in permutations(range(len(fs)),2):
            free=tuple(fs[k] for k in range(len(fs)) if k not in (i,j))
            if set(free)<={'D','V'}:out.add((fs[i],fs[j]))
    return out

def main():
    ap=ArgumentParser()
    ap.add_argument('dest',type=Path)
    a=ap.parse_args()
    ff=tuple(C.G.P.F.relative_sources(False).values())
    YM=C.G.P.F.R.R
    variants={'YM cubic':YM.g3,'YM quartic':YM.g4,'ordinary gaugino':C.M.gaugino_gluon(),
              'ordinary ghost':C.M.ghost_gluon(),'quadratic mixing':C.M.mixing(),
              'gauge antifield plus':C.X.U.jgauge(0),'gauge antifield minus':C.X.U.jgauge(1)}
    out={key:sorted(slots(v)) for key,v in variants.items()}
    assert all(slots(v)<={('V','V')} and slots(v) for v in ff)
    assert all(a!='V' or b=='V' for rows in out.values() for a,b in rows)
    for key in ('gauge antifield plus','gauge antifield minus','quadratic mixing'):
        assert all('V' not in q for q in out[key]) and out[key]
    # Check every allowed source-anchored sequence at effective order four
    # using only the recorded species transition sets.
    def can_line(u,v):
        return u==v and u in ('V','L') or {u,v}=={'c','cb'}
    def test(src,seq):
        live={b for a,b in slots(src) if a=='V'}
        for v in seq:
            live={right for left,right in slots(v) if any(can_line(c,left) for c in live)}
        return 'V' in live
    census=Counter()
    for ch,src,seq,ext in W.four_census():
        if not ch.startswith('gauge-'):continue
        assert all(f in ('V','D') for f,_,_ in ext)
        assert not test(src,seq),(ch,tuple(t.name for t in seq))
        census[(ch,len(seq)+1)]+=1
    assert sum(census.values())==1756
    d={'per_vertex_pairs_with_only_vector_or_antifield_exterior':out,
       'order_four_cycles_checked':[[ch,n,count] for (ch,n),count in sorted(census.items())],
       'num_allowed_cycles_with_gauge_antifield':0,
       'exterior_census_families_removed':['gauge-plus','gauge-minus']}
    a.dest.write_text(json.dumps(d,indent=2)+'\n')
    print(sum(census.values()),d['num_allowed_cycles_with_gauge_antifield'],flush=True)

if __name__=='__main__':main()
