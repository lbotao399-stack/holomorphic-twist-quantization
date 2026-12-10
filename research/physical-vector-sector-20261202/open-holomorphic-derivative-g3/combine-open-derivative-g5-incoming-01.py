#!/usr/bin/env python3
"""Add the independently typed incoming 01 rigid-action sewing once."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('ward_exact',str(H/'combine-open-derivative-g5-gluino-pair-and-previous-linear.py')).load_module()
T=SourceFileLoader('ward_transfer',str(H/'check-open-derivative-g5-transfer-master-labels.py')).load_module()

def main():
    p=ArgumentParser()
    for k in ('base','incoming','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    d=json.loads(a.base.read_text())
    s,=json.loads(a.incoming.read_text())['packets']
    k='quadratic_incoming_01_rigid_action_plus'
    assert (s['pair'],s['family'],s['routed_checks'])==('01','bulk-plus',50)
    assert k not in d['included']
    assert all(S.sympify(s[x])==0 for x in ('literal_pole','literal_explicit_hat_finite'))
    b,m=F.decode(d['signed_exact_mu2_1_including_hat'])
    c,n=F.decode(s['signed_exact_mu2_1_including_hat'])
    e=S.expand(b+c)
    d['signed_exact_mu2_1_including_hat']=F.export(e,{**m,**n})
    d['included'].append(k)
    x=d["literal_total_mu2_1"][-1]
    y=s['literal_finite_at_mu2_1'][-1]
    d["literal_total_mu2_1"]=[[[x[0],y[0]],str(complex(x[1])+complex(y[1]))]]
    d["source_sha256"][a.incoming.name]=sha256(a.incoming.read_bytes()).hexdigest()
    d["scope"]="Partial incoming including the 01 rigid-action-plus sewing, minus lower outgoing, plus ordinary bulk through valence four"
    labels=T.census(T.PRIMARY)['scalar_labels']
    for k,N in [('box',4),('triangle',3)]:
        only=set(labels[N]['true_only'])
        bb={z.name for z in b.free_symbols}&only
        cc={z.name for z in c.free_symbols}&only
        ee={z.name for z in e.free_symbols}&only
        print(k,'previous',len(bb),'added packet',len(cc),'new',len(ee),'cancelled',sorted(bb-ee),flush=True)
    a.out.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print(d["literal_total_mu2_1"])
if __name__=='__main__':main()
