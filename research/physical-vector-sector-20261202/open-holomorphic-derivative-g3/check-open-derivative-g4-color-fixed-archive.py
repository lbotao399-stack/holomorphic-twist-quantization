#!/usr/bin/env python3
"""Compare the corrected four-field projection with both archived outgoing packets."""
from argparse import ArgumentParser
from pathlib import Path
import json
import sympy as S

def read(path):
    return json.loads(path.read_text())

def main():
    p=ArgumentParser()
    p.add_argument("directory",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    d=args.directory
    result={}
    for family in ('rigid','gauge'):
        legacy=d / ("open-relative-g4-ordinary-outgoing-"+family)
        fixed=d / ("g4-color-fixed-"+family+".json")
        reduced=d / ("g4-color-fixed-"+family+"-reduced.json")
        ids=lambda r:(tuple(r[0]),r[1],r[2])
        old={ids(r):r for _,r in (json.loads(line) for line in legacy.with_suffix('.wick.jsonl').read_text().splitlines())}
        new={ids(r):r for r in read(fixed)['rows']}
        assert new.keys()<=old.keys()
        # Raw coefficients, angular pole and explicit finite term,
        # including any rank-zero hatted numerator in the gauge packet.
        assert all(r[6]==old[k][6] for k,r in new.items())
        assert all(not old[k][6] for k in old.keys()-new.keys())
        v=read(legacy.with_suffix('.json'))
        w=read(reduced)
        keys=('pole','barred_finite','explicit_hat_finite')
        for k in keys:
            assert S.expand(S.sympify(w['literal_'+k])+S.sympify(v[k])/4)==0,(family,k,w['literal_'+k],v[k])
        result[family]=dict(live_words=len(new),legacy_words=len(old),
            exact_routed_numerators=sum(len(r[6]) for r in new.values()),
            **{k:w['literal_'+k] for k in keys})
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print({f:{k:v for k,v in r.items() if k!='barred_finite'} for f,r in result.items()},flush=True)
if __name__=="__main__":
    main()
