#!/usr/bin/env python3
"""Cross-check shared-color outgoing angular residues against scalar raw integration."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
A=SourceFileLoader('angular_shared_outgoing',str(H/'replay-open-derivative-g5-outgoing-su2-uv.py')).load_module()
S=A.S

def control(job):
    q,col,vector_expected,kind=job
    fam,word,p,n=q
    if kind=='scalar':
        prior=A.C.settings
        def settings(g,flip):
            assert g==5 and not flip
            mom,pol,_=prior(g,flip)
            return mom,pol,col
        A.C.settings=settings
        try:
            _,r=A.W.worker((fam,5,False,tuple(word),p,n,True,1,0,False))
        finally:A.C.settings=prior
        vals=[S.expand(sum(S.sympify(x[h]) for x in r[6])) for h in (2,3)]
    else:
        _,_,arr=A.run((fam,tuple(word),p,n,0,1,col,False))
        return [q,'canonical network',list(col),arr]
    assert vals==[S.sympify(v) for v in vector_expected],(q,col,vals,vector_expected)
    return [q,kind,list(col),list(map(str,vals))]

def main():
    a=ArgumentParser()
    a.add_argument('vector',type=Path)
    a.add_argument('output',type=Path)
    a.add_argument('--only',choices=('rigid','gauge'))
    a.add_argument('--workers',type=int,default=2)
    b=a.parse_args()
    x=json.loads(b.vector.read_text())
    points=tuple(map(tuple,x['probes']))
    keys=[row[0] for row in x['rows']]
    jobs=[]
    for family in ('rigid','gauge'):
        if b.only and b.only!=family:continue
        relevant=[r for r in x['rows'] if r[0][0]==family and any(z!='0' for a in r[1:] for z in a)]
        if not relevant:continue
        q,bar,hat=min(relevant,key=lambda r:(len(r[0][1]),r[0]))
        j=[j for j,col in enumerate(points) if j>0 and (bar[j]!='0' or hat[j]!='0')]
        assert j,(q,bar,hat)
        for i in sorted({j[0],j[-1]}):jobs.append((q,points[i],(bar[i],hat[i]),'scalar'))
        jobs.append((q,points,None,'canonical'))
    with Pool(b.workers) as p:checks=list(p.imap_unordered(control,jobs,1))
    assert checks
    for q,k,col,v in checks:
        if k=='canonical':assert x['rows'][keys.index(q)][1:]==v,q
    b.output.write_text(json.dumps({'checks':checks,'signed_curvature_source_color_controls':[c for c in checks if c[1]=='scalar'],
                 'verified_coordinates':sum(2 if c[1]=='scalar' else 2*len(points) for c in checks)},indent=1)+'\n')
    print('passed',[(c[0],c[1]) for c in checks],flush=True)
if __name__=='__main__':main()
