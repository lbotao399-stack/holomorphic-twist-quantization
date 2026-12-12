#!/usr/bin/env python3
"""Direct pure-vector incoming lower cycles with all physical SU(2) colors."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('factored_vector',str(H/'replay-open-derivative-g5-ordinary-vector-lower-local.py')).load_module()

def run(j):
    c,k,g,w=j
    p=F.Payload(5)
    p.cols=p.ct=tuple(c)
    out=F.expected_local(p.word(k,g,w))
    val=[str(S.expand(sum((x[i] for x in out.values()),S.S.Zero))) for i in (0,1)]
    for f in (p.colour,p.packed,p.local):f.cache_clear()
    return [c,k,g,w,len(out),val]

def main():
    p=ArgumentParser()
    for n in ('basis','reference','out'):p.add_argument(n,type=Path)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--seed',type=Path)
    p.add_argument('--top-reference',type=Path,help='Compute the five-cubic word only against this independent receipt')
    p.add_argument('--only',action='append',help='SOURCE:POWER:WORD')
    a=p.parse_args()
    pts=tuple(map(tuple,json.loads(a.basis.read_text())['physical_rank7_probes']))
    fixed=F.X.settings(5)[2]
    known={(k,g,w):(b,h) for n,k,g,w,raw,b,h,checks in json.loads(a.reference.read_text())}
    # This packet only covers the lower pure-vector words. Five ordinary
    # cubic vertices attached to the linear source are a separate bank.
    assert len(known)==27
    if a.top_reference:
        t=json.loads(a.top_reference.read_text())
        known={('partial',0,'ccccc'):(t['barred_pole'],t['explicit_hat_finite'])}
    selected=sorted((k,g,w) for k,g,w in known if not a.only or f'{k}:{g}:{w}' in a.only)
    assert selected
    sig=sha256(repr((pts,selected,'explicit-pure-vector-uv-v1')).encode()).hexdigest()
    jn=a.out.with_suffix('.jsonl')
    got={}
    if jn.exists():
        for h,r in map(json.loads,jn.read_text().splitlines()):
            k=(tuple(r[0]),*r[1:4]); assert h==sig and k not in got; got[k]=r
    if a.seed:
        seed=json.loads(a.seed.read_text())
        assert tuple(map(tuple,seed['probes']))==pts
        for row in seed['rows']:
            c,k,g,w,n,val=row
            c=tuple(c); key=(c,k,g,w)
            assert (k,g,w) in selected and c in pts and key not in got
            if c==fixed:assert tuple(val)==tuple(known[k,g,w])
            got[key]=row
    pending=[(c,*q) for q in selected for c in pts if (c,*q) not in got]
    if pending:
        with Pool(a.workers) as pool,jn.open('a',buffering=1) as log:
            for r in pool.imap_unordered(run,pending,chunksize=1):
                c,k,g,w,n,v=r
                if c==fixed:assert tuple(v)==tuple(known[k,g,w]),(r,known[k,g,w])
                got[c,k,g,w]=r
                log.write(json.dumps([sig,r],separators=(',',':'))+'\n')
                print(len(got),len(pts)*len(selected),k,g,w,c,flush=True)
    rows=[got[c,*q] for c in pts for q in selected]
    a.out.write_text(json.dumps({'scope':'Pure-vector incoming '+('five-cubic' if a.top_reference else 'lower')+' loops only, fixed projected first vector polarization from linear supersymmetry. Signed curvature source row; the literal normalization divides by -4. Not the full incoming packet.',
                                  'words':selected,'probes':pts,'rows':rows},indent=1)+'\n')
if __name__=='__main__':main()
