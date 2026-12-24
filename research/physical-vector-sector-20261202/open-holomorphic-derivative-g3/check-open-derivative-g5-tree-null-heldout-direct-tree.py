#!/usr/bin/env python3
"""Replay the held-out tree and evaluate individual unrestricted marked words."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
V=load('replay-open-derivative-g5-ordinary-vector-hexagons')
T=load('replay-open-derivative-g3-ordinary-bulk')
F=load('compress-open-derivative-g5-marked-su2')

def main():
    p=ArgumentParser(description=__doc__)
    for n in ('heldout','basis','marked','output'):p.add_argument(n,type=Path)
    a=p.parse_args()
    def get(n):return json.loads(n.read_text())
    h,u,m=get(a.heldout),get(a.basis)['7'],get(a.marked)
    c=h['physical_colors']
    mom,pol,_=V.settings(5)
    src=T.N.G.P.F.relative_sources(False)
    tree=T.tree(False,mom,pol,c[2:],('V',)*5,3,c[:2],src)
    assert all(z==0 for z in tree.values())
    assert m['probes']==u['probes'] and m['complete'] and m['words']==157
    projection=S.Matrix([[F.column(t,c) for t in u['basis']]])*S.Matrix(u['inverse'])
    vals=[]
    for word,v,_ in m['rows']:
        z=S.expand(-(projection*S.Matrix(list(map(S.sympify,v))))[0]/4)
        if z:vals.append([word,str(z)])
    assert S.expand(sum(S.sympify(z) for _,z in vals))==S.sympify(h['literal_marked'])
    a.output.write_text(json.dumps({'physical_colors':c,'direct_tree_terms':{k:str(v) for k,v in tree.items()},
       'nonzero_marked_word_terms':vals,'nonzero_marked_words':len(vals),'literal_marked_sum':h['literal_marked']},indent=2)+'\n')
    print('direct tree',tree,'nonzero marked words',len(vals),flush=True)
if __name__=='__main__':main()
