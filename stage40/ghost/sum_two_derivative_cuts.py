#!/usr/bin/env python3
"""Group the exact retained two-derivative ghost-pair coefficients by open color."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sympy as S
from graphs_two_derivatives import L

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('source','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    raw=a.source.read_bytes()
    d=json.loads(raw)
    assert [r[0] for r in d['rows']]==list(range(len(d['rows'])))
    totals=defaultdict(lambda:defaultdict(lambda:[S.S.Zero,S.S.Zero]))
    words=Counter()
    ext=[("L",0,"C"),("L",1,"D"),("V",2,"E"),("V",3,"F")]
    for _,channel,_,recs in d['rows']:
        if recs:words[channel]+=len(recs)
        for row in recs.values():
            for c,z in row.items():
                for j,name in enumerate(('pole','fin')):
                    totals[channel][c][j]+=S.sympify(z[name])
    # Paper I uses minus the engine ghost and replaces the engine
    # curvature by its physical normalization. Convert only after summing.
    converted={}
    for c in sorted(totals['operator'].keys()|totals['bulk'].keys()):
        q=[S.expand(2*S.I*L.bps_part(totals['operator'][c][j]+totals['bulk'][c][j],ext)) for j in (0,1)]
        if any(q):converted[c]=list(map(str,q))
    table={ch:{c:[str(S.expand(x)) for x in z] for c,z in sorted(by.items())} for ch,by in sorted(totals.items())}
    out={'scope':'Bare retained operator plus bulk cuts at order g^4; printed finite pair term still separate.',
         'source_sha256':sha256(raw).hexdigest(),'direction':d['direction'],
         'nonzero_unprojected_word_records':words,'engine_columns':['pole','finite'],
         'independent_engine_operator_and_bulk':table,'physical_projected_sum':converted}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(words,len(converted),flush=True)
if __name__=='__main__':
    main()
