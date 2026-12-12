#!/usr/bin/env python3
"""Exact SU(2) chain-color zero certificate for the five targeted box cuts."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
H=Path(__file__).resolve().parent
D=SourceFileLoader('box_target',str(H/'check-open-derivative-g5-antifield-six-target-cuts.py')).load_module()
COLORS=(1,2,3,1,2)
SPECIAL='box_3_5_29_6_30_12'

def eps(a,b,c):
    if len({a,b,c})<3:return 0
    return 1 if (a,b,c) in {(1,2,3),(2,3,1),(3,1,2)} else -1

def path(w,start):
    v=[int(i==start) for i in (1,2,3)]
    for i in w:
        v=[sum(v[a-1]*eps(a,COLORS[i],c) for a in (1,2,3)) for c in (1,2,3)]
    return v[2-start]

def main():
    p=ArgumentParser()
    for x in ('cut_receipt','out'):p.add_argument(x,type=Path)
    a=p.parse_args()
    ref=json.loads(a.cut_receipt.read_text())
    options=D.census(D.T.PRIMARY,ref['control_labels'])
    docs={}
    for key,ls in options.items():
        rows=[[''.join(map(str,w)),list(ix),path(w,1),path(w,2)] for w,ix in ls]
        docs[key]={'exact_chain_rows':rows,'nonzero_gaugino_antifield_positions':sorted({w.index('0') for w,_,x,y in rows if x or y})}
    for ch,g,k,w,ix,*_ in ref['cut_rows']:
        assert any((u,i)==(w,ix) and (a or b) for u,i,a,b in docs[k]['exact_chain_rows'])
    # Six denominators at order five use five cubic vertices and a two-leg
    # source: their color chain is a product of five adjoint generators between
    # input colors 1 and 2. The only allowed external antifield is at the rigid
    # cubic vertex. Both endpoint assignments are retained above.
    assert docs[SPECIAL]['nonzero_gaugino_antifield_positions']==[0,4]
    out={'exterior_colors':COLORS,'source_colors':[1,2],'boxes':docs}
    ch='rigid-minus/partial'
    minus_left=sum(D.S.sympify(z) for c,w,k,o,ix,d,z in ref['cut_rows'] if (c,w,k)==(ch,'ccccr',SPECIAL))
    assert minus_left
    out['projected_rigid_minus_end_word']=str(minus_left)
    out['current_witness_residual']=ref['residual_with_present_words'][SPECIAL]
    if (ch,'rcccc') not in map(tuple,ref['words']):
        assert D.S.expand(minus_left+D.S.sympify(out['current_witness_residual']))==0
        out['remaining_for_zero']='Only rcccc can reach this box within the six-denominator antifield packet; its value needs an independent check.'
    a.out.write_text(json.dumps(out,indent=2)+'\n')
    print({k:x['nonzero_gaugino_antifield_positions'] for k,x in docs.items()},flush=True)
if __name__=='__main__':main()
