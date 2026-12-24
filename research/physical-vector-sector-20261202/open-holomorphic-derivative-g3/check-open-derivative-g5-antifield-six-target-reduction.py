#!/usr/bin/env python3
"""Cross-check targeted expression against unselected Laurent reduction."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from itertools import combinations
import json
import sympy as S

H=Path(__file__).resolve().parent
D=SourceFileLoader('target_cut',str(H/'check-open-derivative-g5-antifield-six-target-cuts.py')).load_module()
G=SourceFileLoader('target_laurent',str(H/'integrate-open-derivative-g5-mixed-upper-grouped.py')).load_module()

def main():
    p=ArgumentParser()
    for k in ('groups','direct','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    expected=json.loads(a.direct.read_text())['signed_barred_coefficients']
    target={k:S.Symbol(k) for k in next(iter(expected.values()))}
    got=defaultdict(lambda:S.S.Zero)
    rows=[]
    for ch,r,n,ps in json.loads(a.groups.read_text())['groups']:
        r=tuple(map(tuple,r))
        can={D.T.label(s) for s in combinations(r,4)}&target.keys()
        if not can:continue
        _,x=G.work((r,[(ch,n,ps)]))
        ((_,_,f,_),)=x
        f=S.sympify(f)
        for k in sorted(can):
            v=f.coeff(target[k])
            got[ch,k]+=v
            rows.append([ch,r,k,str(v)])
    assert rows
    for ch in sorted({x[0] for x in rows}):
        v={k:str(S.expand(got[ch,k])) for k in target}
        assert v==expected[ch+'/partial'],(ch,v,expected[ch+'/partial'])
        print(ch,v,flush=True)
    a.out.write_text(json.dumps({'exact_reduction_rows':rows,'all_equal':True},indent=2)+'\n')
if __name__=='__main__':main()
