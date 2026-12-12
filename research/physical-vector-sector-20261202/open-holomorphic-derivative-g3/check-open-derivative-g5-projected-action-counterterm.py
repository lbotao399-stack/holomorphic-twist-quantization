#!/usr/bin/env python3
"""Construct the strict-barred g^5 action counterterm bracket independently."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
V=load('check-open-derivative-g4-projected-counterterms')
B=load('replay-open-derivative-g5-ordinary-bulk-sewings')

def action(g):
    ans={}
    for n in (2,3):
        for _,which,spec,args in (B.jobs(g,n) if g==5 else V.L.jobs(g,n)):
            p,q,ext,cs,w=args
            if n==2 and which=='Euler':
                t=w*V.dy(q[0]@V.euler_map(p[1],q[1]))
                ct=V.rescale(t,('lambda','lambda'))
            elif n==2 and which=='rigid':
                t=-w*V.dy(q[0]@(V.M.QV_bar_spinor()@q[1]))
                ct=V.rescale(t,('Vd','lambda'))
            elif which=='Euler':
                t=w*V.direct_cubic(*q,cs[2:])
                ct=V.rescale(t,('g','V','lambda','lambda'))
            else:t=ct=S.S.Zero
            key=(spec,which,*cs[2:])
            assert key not in ans
            ans[key]=[S.expand(t),S.expand(ct)]
    return ans

def main():
    p=ArgumentParser()
    for k in ('bulk_lower','output'):p.add_argument(k,type=Path)
    a=p.parse_args()
    assert {k:tuple(x) for k,x in action(4).items()}==V.tree_rows(4)
    rows=action(5)
    assert len(rows)==7
    # Local action dimensions. A Majorana pair costs three; the rigid pair
    # comprises the vector antifield, the gluino, and its constant SUSY ghost.
    # Euler admits at most one exterior vector; the projected rigid action
    # has only its bilinear term (the gauge BRST ghost is a distinct channel).
    assert 2*S.Rational(3,2)+2>4
    assert 3+S.Rational(3,2)-S.Rational(1,2)+1>4
    for n in (4,5):
        assert all(len(s)==6-n for _,_,s,args in B.jobs(5,n))
    raw=a.bulk_lower.read_bytes()
    loop={(r['spectator'],r['which'],*r['colors']):S.sympify(r['total'][0])
          for r in json.loads(raw)['rows']}
    assert rows.keys()==loop.keys()
    assert all(S.expand(ct+loop[k])==0 for k,(_,ct) in rows.items())
    total=S.expand(sum(ct for _,ct in rows.values()))
    # The supports are independent of the fixed external probe. For the
    # particular bulk restoration and this source there are no conjugates.
    source_axes={s.f for anti in (False,True)
              for src in V.X.A.N.G.P.F.relative_sources(anti).values()
              for t in src.terms for s in t.slots}
    assert source_axes=={'V','D'}
    assert not source_axes & {'Vd','L'}
    literal=-total/4
    assert literal==-3-3*S.I
    report={'source_sha256':sha256(raw).hexdigest(),'scope':'fixed open-color derivative projection, action bracket only',
            'rows':[dict(spectators=k[0],channel=k[1],colors=k[2:],tree=str(t),signed_curvature_action_pole=str(ct),
                literal_action_pole=str(-ct/4),opposite_bulk_pole=str(loop[k])) for k,(t,ct) in sorted(rows.items())],
            'literal_action_pole':str(literal),'literal_finite_restoring_direct_bracket':'0',
            'two_point_and_cubic_bulk_poles_match':True}
    a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)
if __name__=='__main__':
    main()
