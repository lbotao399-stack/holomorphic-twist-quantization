#!/usr/bin/env python3
"""Evaluate the lower-valence local bulk packet for the 15 open SU(2) coordinates."""
from argparse import ArgumentParser
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json, hashlib
import sympy as S

H=Path(__file__).resolve().parent
G=SourceFileLoader('bulk_open_uv',str(H/'replay-open-derivative-g5-ordinary-bulk-sewings.py')).load_module()
A=G.A
ANGULAR=A.J.M.P.D.ANGULAR_SCALE

@lru_cache(None)
def configs(n,ch):
    return tuple(G.candidate_configs(n,ch))

def work(c):
    out=[]
    for n,channels in ((2,('Euler','rigid')),(3,('Euler',))):
        for _,ch,s,(mom,pol,ext,cs,w) in G.jobs(5,n,c,channels):
            ret=[S.S.Zero,S.S.Zero]
            for fam,src,seq,rot in configs(n,ch):
                uv=A.Bulk(mom,pol,ext,cs,True)
                uv.run(src,seq,ext,order=sum(v.order for v in seq))
                for i,h in ((0,1),(1,-2)):
                    ret[i]+=rot*w*h*sum(A.J.dyadic(row.get(i,0)) for row in uv.rows.values())/ANGULAR
            out.append([n,ch,s,list(cs[2:]),*[str(S.expand(x)) for x in ret]])
    return [c,out]

def total(rows):
    return [S.expand(-sum((S.sympify(r[i]) for r in rows), S.S.Zero)/4) for i in (4,5)]

def main():
    p=ArgumentParser()
    for n in ('basis','bounds','reference','out'):p.add_argument(n,type=Path)
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    bounds=json.loads(a.bounds.read_text())['maximal_superficial_loop_degrees']
    assert set(k for k,v in bounds.items() if v>=0)=={'2/Euler','2/rigid','3/Euler'}
    vals=tuple(tuple(c) for c in json.loads(a.basis.read_text())['physical_rank7_probes'])
    fixed=G.C.settings(5,False)[2]
    assert fixed in vals
    _,existing=work(fixed)
    reference=json.loads(a.reference.read_text())
    assert total(existing)==[S.sympify(reference[k]) for k in ('literal_pole','literal_explicit_hat_finite')]
    oldp={(x['valence'],x['channel'],x['spectators']):[S.sympify(x[k]) for k in ('pole','hat')]
          for x in reference['packets']}
    for key,expected in oldp.items():
        rows=[r for r in existing if tuple(r[:3])==key]
        assert total(rows)==expected,(key,rows,expected)
    order=tuple(c for c in vals if c!=fixed)
    with Pool(a.workers) as pool:
        got=dict((tuple(c),r) for c,r in pool.imap_unordered(work,order))
    got[fixed]=existing
    result={ 'scope':'Fixed kinematics and polarizations, all independent SU(2) color coordinates. Euler and rigid ordinary bulk only. Higher bulk valences omitted by the independent degree certificate; finite barred amplitudes are not omitted from any complete Ward sum.',
        'literal_units':'g^5/(4 pi)^2','bounds_sha256':hashlib.sha256(a.bounds.read_bytes()).hexdigest(),
        'fixed_scalar_packet_checks':len(oldp)*2,
        'probes':vals,'literal_pole_and_explicit_hat':[list(map(str,total(got[c]))) for c in vals],
        'signed_curvature_source_packets':[got[c] for c in vals]}
    a.out.write_text(json.dumps(result,indent=1)+'\n')
    print(result['literal_pole_and_explicit_hat'],flush=True)
if __name__=='__main__':main()
