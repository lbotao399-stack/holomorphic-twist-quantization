#!/usr/bin/env python3
"""Replace exactly one previously subtracted outgoing amplitude."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
F=SourceFileLoader('signed_ward_exact',str(H/'combine-open-derivative-g5-gluino-pair-and-previous-linear.py')).load_module()
T=SourceFileLoader('transfer',str(H/'check-open-derivative-g5-transfer-master-labels.py')).load_module()

def main():
    p=ArgumentParser()
    for k in ('base','low','full','out'):p.add_argument(k,type=Path)
    p.add_argument('--same-census',action='store_true',
                   help='Replace an existing full amplitude by a corrected full replay of the same vertex-word census')
    a=p.parse_args()
    d,low,full=(json.loads(getattr(a,k).read_text()) for k in ('base','low','full'))
    fam=low['family']
    assert fam==full['family'] and fam in ('rigid','gauge')
    l={(n,j) for n,j in low['candidate_live_words']}
    u={(n,j) for n,j in full['candidate_live_words']}
    if a.same_census:
        assert l==u and max(n for n,_ in l)==(6 if fam=='gauge' else 5),(fam,l,u)
        assert a.low.resolve()!=a.full.resolve()
    else:
        assert l<u
    key=fam+'_outgoing'
    assert d['source_sha256'][key]==sha256(a.low.read_bytes()).hexdigest()
    bx,br=F.decode(d['signed_exact_mu2_1_including_hat'])
    lx,lr=F.decode(low['signed_exact_mu2_1_including_hat'])
    fx,fr=F.decode(full['signed_exact_mu2_1_including_hat'])
    out=S.expand(bx+lx-fx)
    allowed=T.census(T.PRIMARY)['scalar_labels']
    for n in (3,4):
        genuine=set(allowed[n]['true_only'])
        assert all(S.expand((lx-fx).coeff(S.Symbol(k)))==0 for k in genuine)
    d['signed_exact_mu2_1_including_hat']=F.export(out,br|lr|fr)
    for k,field in [('literal_pole','pole'),('literal_explicit_hat_finite','explicit_hat_finite')]:
        d[k]=str(S.expand(S.sympify(d[k])+S.sympify(low[field])-S.sympify(full[field])))
    old=d['literal_total_mu2_1'][-1]
    lo,hi=low['literal_finite_mu2_1'][-1],full['literal_finite_mu2_1'][-1]
    d['literal_total_mu2_1']=[[[old[0],lo[0],hi[0]],str(complex(old[1])+complex(lo[1])-complex(hi[1]))]]
    d['source_sha256'][key]=sha256(a.full.read_bytes()).hexdigest()
    d['scope'] += ('; replaced legacy '+fam+' outgoing projection with all exterior colors pinned'
                   if a.same_census else '; substituted whole '+fam+' outgoing amplitude for low-valence part')
    a.out.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print(d['literal_pole'],d['literal_explicit_hat_finite'],d['literal_total_mu2_1'][-1][1],flush=True)

if __name__=='__main__':
    main()
