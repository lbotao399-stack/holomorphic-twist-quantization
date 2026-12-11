#!/usr/bin/env python3
"""Independent denominator-first control of one nonhistorical nonlinear minus-source channel."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
D=SourceFileLoader('nonlinear_angular',str(H/'replay-open-derivative-g5-nonlinear-source-minus-su2-uv.py')).load_module()

def main():
    p=ArgumentParser()
    p.add_argument('angular',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    d=json.loads(a.angular.read_text())
    physical=(2,3,1,1,1,2,2)
    selected=[j for j in D.A.E.sewings(5,physical) if j[0]=='04' and j[1]=='source-minus']
    assert len(selected)==1
    label,ch,mom,pol,f,c=selected[0]
    key=D.jobkey(selected[0])
    ref=[r for r in d['row_literal_uv_and_hat'] if (r[0],tuple(r[1]),r[2])==key]
    assert len(ref)==1
    D.M.C.weight=D.A.weight
    rows=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for src,seq,ext in D.configs(len(mom)):
        u=D.M.Ring(mom,pol,f,c,False)
        u.run(src,seq,ext,order=len(mom))
        for route,d in u.rows.items():
            for k,x in d.items():rows[route][k]+=D.M.dyadic(x)
    route_values=[[r,*map(str,D.M.simplex_local(r,{k:v for k,v in vv.items() if v}))]
                  for r,vv in sorted(rows.items())]
    total=[S.expand(-sum((S.sympify(r[i]) for r in route_values),S.S.Zero)/4) for i in (1,2)]
    assert total==list(map(S.sympify,ref[0][4])),(key,total,ref)
    ans={'physical_colors':physical,'sewn_packet_and_tree_weight':key,
         'routes':len(route_values),'literal_pole_then_hat':list(map(str,total))}
    a.out.write_text(json.dumps(ans,indent=1)+'\n')
    print(ans,flush=True)
if __name__=='__main__':main()
