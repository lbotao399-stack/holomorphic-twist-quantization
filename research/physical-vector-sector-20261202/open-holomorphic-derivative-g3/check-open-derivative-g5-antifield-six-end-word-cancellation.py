#!/usr/bin/env python3
"""Check the sole outstanding end-word contribution to one master exactly."""
from argparse import ArgumentParser
from pathlib import Path
from importlib.machinery import SourceFileLoader
from hashlib import sha256
import json
H=Path(__file__).resolve().parent
B=SourceFileLoader('color',str(H/'check-open-derivative-g5-antifield-six-path-color.py')).load_module()
D=B.D
K=B.SPECIAL

def main():
    p=ArgumentParser()
    for x in ('reference','color','selected','out'):p.add_argument(x,type=Path)
    a=p.parse_args()
    ref=json.loads(a.reference.read_text())
    col=json.loads(a.color.read_text())
    assert col['boxes'][K]['nonzero_gaugino_antifield_positions']==[0,4]
    raw=a.selected.read_bytes()
    assert raw.endswith(b'\n')
    line,=raw.splitlines()
    _,(g,ch,p,word,kind,n,ws)=json.loads(line)
    assert (g,ch,p,word,kind)==(5,'rigid-minus/partial',0,'rcccc','raw') and n
    expected={(w,tuple(ix)) for w,ix,x,y in col['boxes'][K]['exact_chain_rows'] if w[0]=='0' and (x or y)}
    assert len(expected)==2
    by={tuple(map(tuple,r)):n for r,n in ws}
    rows=[]
    for w,ix in sorted(expected):
        q=D.routes(D.T.PRIMARY,tuple(map(int,w)))
        z,gram=D.cut(q,ix,by[q])
        rows.append([w,list(ix),str(gram),str(z)])
    assert len(ws)==len(rows)
    signed=D.S.expand(sum(D.S.sympify(row[-1]) for row in rows))
    previous=D.S.sympify(ref['residual_with_present_words'][K])
    first=sum(D.S.sympify(z) for c,w,k,o,ix,d,z in ref['cut_rows'] if (c,w,k)==(ch,'ccccr',K))
    assert signed==D.S.expand(first),(signed,first)
    assert D.S.expand(previous+signed)==0,(previous,signed)
    a.out.write_text(json.dumps({'master':K,'selected_journal_sha256':sha256(raw).hexdigest(),
        'exact_final_word_rows':rows,'prior_residual':str(previous),'signed_final_word':str(signed),
        'signed_remaining_with_this_channel':'0',
        'scope':'One fixed-projection nonlocal coefficient; no conclusion about additional unclassified full-transfer topologies.'},indent=2)+'\n')
    print(K,signed,'zero residual after both end words',flush=True)
if __name__=='__main__':main()
