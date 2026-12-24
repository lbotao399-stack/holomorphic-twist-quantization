#!/usr/bin/env python3
"""Direct strict-barred bulk action pole at every fixed-kinematics SU(2) color coordinate."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
C=SourceFileLoader('g5_ct_all_su2',str(H/'check-open-derivative-g5-projected-action-counterterm.py')).load_module()
V,B=C.V,C.B

def action(colors):
    rows={}
    for n in (2,3):
        for _,which,spec,args in B.jobs(5,n,colors=colors):
            p,q,ext,cs,w=args
            if n==2 and which=='Euler':
                t=w*V.dy(q[0]@V.euler_map(p[1],q[1]))
                c=V.rescale(t,('lambda','lambda'))
            elif n==2 and which=='rigid':
                t=-w*V.dy(q[0]@(V.M.QV_bar_spinor()@q[1]))
                c=V.rescale(t,('Vd','lambda'))
            elif which=='Euler':
                t=w*V.direct_cubic(*q,cs[2:])
                c=V.rescale(t,('g','V','lambda','lambda'))
            else:t=c=S.S.Zero
            key=(n,which,spec,tuple(cs[2:]))
            assert key not in rows
            rows[key]=S.expand(c)
    return rows

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('bulk','heldout','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    bank=json.loads(a.bulk.read_text())
    held=json.loads(a.heldout.read_text())
    rows=[]
    for col,b in zip(bank['probes'],bank['signed_curvature_source_packets']):
        d=action(col)
        loop={(n,ch,sp,tuple(c)):S.sympify(pole) for n,ch,sp,c,pole,hat in b}
        assert set(loop)<=set(d),(col,d.keys(),loop.keys())
        # The independent bulk rank bound removes the rigid cubic loop
        # from the UV bank; its local action also has no such cubic vertex.
        assert all(k[:2]==(3,'rigid') and d[k]==0 for k in d.keys()-loop.keys())
        assert all(d[k]+loop[k]==0 for k in loop),(col,d,loop)
        rows.append({'physical_colors':col,'literal_action_pole':str(S.expand(-sum(d.values(),S.S.Zero)/4)),
                     'signed_curvature_source_rows':[[k,str(v)] for k,v in sorted(d.items())]})
        print(col,len(d),rows[-1]['literal_action_pole'],flush=True)
    q=held['physical_colors']
    d=action(q)
    actual=S.expand(-sum(d.values(),S.S.Zero)/4)
    projected=S.expand(sum(S.sympify(w)*S.sympify(r['literal_action_pole'])
                            for w,r in zip(held['ordered_zero_based_probe_weights'],rows)))
    assert actual==projected
    a.output.write_text(json.dumps({'scope':'Singular strict-barred bulk action counterterm only. Neither source nor output counterterms nor unrestricted finite action normalizations.',
        'ordered_bulk_pole_comparisons':sum(len(q) for q in bank['signed_curvature_source_packets']),
        'rows':rows,'heldout_direct_literal_action_pole':str(actual)},indent=2)+'\n')
    print('heldout action singular pole',actual,flush=True)
if __name__=='__main__':main()
