#!/usr/bin/env python3
"""Assemble the ordinary bare pole and the explicit hatted slots at all fixed SU(2) colors."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
W=SourceFileLoader('assemble_sewn_colors',str(H/'replay-open-derivative-g5-nonlinear-incoming.py')).load_module()
def key(k):
    ch,l,c,w=k
    return ch,l,tuple(c),w

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('banks',type=Path)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    hashes={}
    def read(n):
        b=(a.banks/(n+'.json')).read_bytes()
        hashes[n]=sha256(b).hexdigest()
        return json.loads(b)
    bank={}
    independent_control=[]
    for n in ('g5-nonlinear-shared-rigid04-sharded','g5-nonlinear-shared-rigid-minus-sharded'):
        d=read(n)
        independent_control.extend(d['independent_scalar_replay'])
        for l,ch,_,rows,_ in d['rows']:
            for k,z in rows:
                assert k[:2]==[ch,l] and ch=='bulk-minus' and key(k) not in bank
                bank[key(k)]=list(map(S.sympify,z))
    partial=read('g5-ordinary-su2-partial-uv')
    marked=read('g5-marked-all-su2-compressed')
    proofs=read('g5-linear-incoming-all-uv')
    degree=read('g5-nonlinear-antifield-degree-summary')
    assert degree['results']['4']['possible_UV_sites']==0
    assert proofs['rigid_curvature_coefficients_by_weights_plus_zero_minus']==[['0','I/4','0'],['0','0','I/2']]
    assert read('g5-nonlinear-triple-unprojected')['counts']['sitewise_zero_open_lorentz']==544
    assert marked['physical_rank7_probes']==[c for c,_ in partial['pole_and_explicit_hat']]
    rows=[]
    seen=set()
    for i,(c,inc) in enumerate(partial['pole_and_explicit_hat']):
        keys=[]
        for l,ch,_,_,w,col in W.E.sewings(5,tuple(c)):
            if ch=='bulk-minus':keys.append((ch,l,tuple(col),str(W.M.dyadic(w))))
        seen.update(keys)
        sewn=[S.expand(sum((bank[k][i] for k in keys),S.S.Zero)) for i in range(2)]
        p,h=[S.expand(S.sympify(q)+r) for q,r in zip(inc,sewn)]
        rows.append({'physical_colors':c,'rigid_minus_loop_keys':keys,
                     'rigid_minus_pole_then_hat':list(map(str,sewn)),
                     'ordinary_bare_pole_then_explicit_hat':[str(p),str(h)],
                     'barred_finite_target_if_ward_matches':str(S.expand(S.sympify(marked['literal_probe_values'][i])-h))})
    assert seen==bank.keys()
    assert set(row['physical_colors'][0] for row in rows)=={1,2}
    assert rows[0]['ordinary_bare_pole_then_explicit_hat']==['0','-1233/320 - 1559*I/384']
    assert rows[1]['ordinary_bare_pole_then_explicit_hat']==['0','0']
    out={'scope':'Bare ordinary Ward sum at the fixed physical momenta and polarizations: UV pole and explicit hatted slots only. The marked column is not a calculation of the barred finite term. Counterterms are separate.',
         'literal_units':'g^5/(4 pi)^2','input_sha256':hashes,'independent_nonzero_rigid_controls':independent_control,
         'color_probes':len(rows),'distinct_rigid_minus_loop_packets':len(bank),
         'nonzero_bare_poles':sum(S.sympify(r['ordinary_bare_pole_then_explicit_hat'][0])!=0 for r in rows),'rows':rows}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(out['color_probes'],out['distinct_rigid_minus_loop_packets'],out['nonzero_bare_poles'],flush=True)
if __name__=='__main__':main()
