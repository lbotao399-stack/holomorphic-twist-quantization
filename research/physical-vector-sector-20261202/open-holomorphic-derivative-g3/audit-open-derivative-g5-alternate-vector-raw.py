#!/usr/bin/env python3
"""Test whether each incoming pure-vector raw integrand scales with the tree."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
import json
from multiprocessing import Pool
from pathlib import Path
import sympy as S

HERE=Path(__file__).resolve().parent
F=SourceFileLoader('local_vector_cycle',str(HERE/'replay-open-derivative-g5-ordinary-vector-lower-local.py')).load_module()
COLORS=(2,3,1,1,1,2,2)

def run(job):
    color,ref,ratio=job
    _,kind,power,word,original,*_=ref
    p=F.Payload(5)
    p.cols=p.ct=color
    raw=F.raw_payload(p.word(kind,power,word))
    pending=F.decode(raw)
    prior=F.decode(original)
    checks=0
    failed=[]
    for r in sorted(prior.keys()|pending.keys()):
        h=prior.get(r,{})
        a=pending.get(r,{})
        for e in sorted(h.keys()|a.keys()):
            old=h.get(e,S.S.Zero); new=a.get(e,S.S.Zero)
            checks+=1
            if new!=ratio*old:
                failed.append([r,e,str(old),str(new)])
    return [kind,power,word,len(raw),checks,len(failed),failed[:2],raw]

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('reference','color_bank','out'):p.add_argument(n,type=Path)
    p.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    ref=json.loads(a.reference.read_bytes())
    b=json.loads(a.color_bank.read_bytes())
    fixed=F.X.settings(5)[2]; assert fixed==(1,2,1,2,3,1,2)
    probes=json.loads((a.color_bank.parent/'g5-outgoing-su2-uv-full.json').read_bytes())['probes']
    t=b['tree_color_vector_signed_curvature_source']
    ratio=S.sympify(t[probes.index(list(COLORS))])/S.sympify(t[probes.index(list(fixed))])
    assert ratio==-6
    journal=a.out.with_suffix('.jsonl')
    signature=sha256(repr((sha256(a.reference.read_bytes()).hexdigest(),COLORS,str(ratio))).encode()).hexdigest()
    found={}
    if journal.exists():
        for sig,row in map(json.loads,journal.read_text().splitlines()):
            assert sig==signature and tuple(row[:3]) not in found
            found[tuple(row[:3])]=row
    jobs=[(COLORS,r,ratio) for r in ref if tuple(r[1:4]) not in found]
    if jobs:
        with Pool(a.workers) as pool,journal.open('a',buffering=1) as log:
            for row in pool.imap_unordered(run,jobs):
                found[tuple(row[:3])]=row
                log.write(json.dumps([signature,row],separators=(',',':'))+'\n')
                print(len(found),row[:7],flush=True)
    assert len(found)==len(ref)
    a.out.write_text(json.dumps({'scope':'Pointwise test of alternate pure-vector incoming integrands. No Ward input.',
        'colors':COLORS,'tree_ratio':str(ratio),'words':len(found),
        'coefficient_checks':sum(row[4] for row in found.values()),
        'mismatching_coefficients':sum(row[5] for row in found.values()),
        'rows':[row[:7] for _,row in sorted(found.items())]},indent=2)+'\n')
if __name__=='__main__':
    main()
