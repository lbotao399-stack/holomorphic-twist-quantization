#!/usr/bin/env python3
"""Add both rigid action-antifield pair-04 sewings, without double counting."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
F=load('combine-open-derivative-g5-gluino-pair-and-previous-linear')
T=load('check-open-derivative-g5-transfer-master-labels')

def main():
    a=ArgumentParser()
    for n in ('previous','packet','dest','support'):a.add_argument(n,type=Path)
    a=a.parse_args()
    p=json.loads(a.previous.read_text());r=json.loads(a.packet.read_text())
    assert {(k['pair'],k['family']) for k in r['packets']}=={('04','bulk-plus'),('04','bulk-minus')}
    assert all('quadratic_rigid_action_pair04' not in k for k in p['included'])
    q=r['total']
    u,m=F.decode(p['signed_exact_mu2_1_including_hat'])
    v,n=F.decode(q['signed_exact_mu2_1_including_hat'])
    w=S.expand(u+v)
    new=dict(included=[*p['included'],'quadratic_rigid_action_pair04'],
             signed_exact_mu2_1_including_hat=F.export(w,{**m,**n}))
    for k in ('literal_pole','literal_explicit_hat_finite'):
        new[k]=str(S.expand(S.sympify(p[k])+S.sympify(q[k])))
    a.dest.write_text(json.dumps(new,separators=(',',':'))+'\n')
    cat=T.census(T.PRIMARY)['scalar_labels']
    s={}
    for j,k in ((4,'box'),(3,'triangle')):
        old,added,all_new=({x.name for x in z.free_symbols if x.name.startswith(k+'_')} for z in (u,v,w))
        s[k]={}
        for group,z in [('all',old|added|all_new),('full_transfer',cat[j]['true_only']),('alias',cat[j]['proper_only'])]:
            z=set(z)
            s[k][group]={'before':len(old&z),'after':len(all_new&z),'packet':len(added&z),
                         'added_labels':sorted(all_new&z-old),'canceled_labels':sorted(old&z-all_new),
                         'changed_live':len(old&all_new&added&z)}
    out={k:new[k] for k in ('literal_pole','literal_explicit_hat_finite')}
    out['master_support']=s
    a.support.write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)

if __name__=='__main__':main()
