#!/usr/bin/env python3
"""Read completed route coefficients only after verifying full support coverage."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
J=load('replay-open-derivative-g5-nonlinear-word-journal')
T=load('check-open-derivative-g5-transfer-master-labels')

def main():
    p=ArgumentParser()
    for k in ('ward','support','directory','output'):p.add_argument(k,type=Path)
    p.add_argument('--pairs',nargs='+',choices=('13','24','34'),required=True)
    a=p.parse_args()
    w=json.loads(a.ward.read_text())['signed_exact_mu2_1_including_hat']
    support=json.loads(a.support.read_text())
    output={}
    for pair in a.pairs:
        src=a.directory/f'g5-nonlinear-word-{pair}.jsonl'
        jobs=[j for j in J.W.E.sewings(5) if j[0]==pair and j[1] in ('gluino-pair','vector-antifield')]
        assert len(jobs)==2
        specs=[J.specs(j) for j in jobs]
        allids=[]
        for i,sp in enumerate(specs):
            for k,(source,seq,ext) in enumerate(sp):
                allids.append([i,k,source.name,source.terms[0].order,tuple(v.name for v in seq),ext])
        sig=sha256(json.dumps([list(map(J.W.E.exact,jobs)),allids],sort_keys=True).encode()).hexdigest()
        raw={}
        for line in src.read_text().splitlines():
            h,r=json.loads(line)
            key=tuple(r[:2])
            assert h==sig and key not in raw
            raw[key]=r
        full={(r[0],r[1]) for r in allids}
        if raw.keys()!=full:
            assert raw.keys()<full
            output[pair]={'phase':'wick','complete':len(raw),'expected':len(full)}
            continue
        target={k:n for typ,n in [('box',4),('triangle',3)] for k in support[typ][pair]}
        vals={k:{} for k in target};counts={k:{} for k in target}
        route_inputs={}
        for i,job in enumerate(jobs):
            family=job[1]
            ws=[raw[i,k] for k in range(len(specs[i]))]
            ss=sha256(json.dumps(ws,separators=(',',':')).encode()).hexdigest()
            routes={tuple(map(tuple,q)) for r in ws for typ in r[3] for q,vals in typ if vals}
            rp=a.directory/f'g5-nonlinear-word-{pair}.route-{i}.jsonl'
            done={}
            if rp.exists():
                lines=rp.read_text().splitlines()
                route_inputs[family]=sha256(("\n".join(lines)+"\n").encode()).hexdigest()
                for line in lines:
                    h,row,live=json.loads(line)
                    rt=tuple(map(tuple,row[0]))
                    assert h==ss and rt in routes and rt not in done
                    done[rt]=row
            for k,n in target.items():
                relevant={r for r in routes if any(T.label(rr)==k for rr in combinations(tuple(dict.fromkeys(r)),n))}
                counts[k][family]=[len(relevant&done.keys()),len(relevant)]
                if not relevant<=done.keys():continue
                value=S.expand(sum((S.sympify(done[r][2]).coeff(S.Symbol(k)) for r in relevant),S.S.Zero))
                # All finite expressions in the route journal are signed curvature coefficients.
                vals[k][family]=-value/4
        info={}
        for k,n in target.items():
            typ='box' if n==4 else 'triangle'
            origin=-S.sympify(w[typ+'_coefficients'].get(k,'0'))/4
            done=len(vals[k])==2
            b=S.expand(origin+sum(vals[k].values())) if done else None
            if done:assert b==0,(k,origin,vals[k],b)
            info[k]={'complete':done,'prior_literal':str(origin),'individual_literal':{j:str(z) for j,z in vals[k].items()},
                     'residual_literal':str(b) if done else None,'route_coverage':counts[k]}
        output[pair]={'phase':'routes','completed':sum(r['complete'] for r in info.values()),'expected':len(info),
                      'ledger_sha256':route_inputs,'master_rows':info}
    a.output.write_text(json.dumps(output,indent=2)+'\n')
    print({p:{k:v for k,v in r.items() if k in ('phase','complete','completed','expected')} for p,r in output.items()},flush=True)

if __name__=='__main__':
    main()
