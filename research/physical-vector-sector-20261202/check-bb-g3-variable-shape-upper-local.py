#!/usr/bin/env python3
"""Direct symbolic local pole and BMHV hat amplitudes of the seven upper packets."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from importlib.machinery import SourceFileLoader
from itertools import product
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(s):return SourceFileLoader(s,str(H/(s+".py"))).load_module()
M=load("check-bb-g3-variable-shape-boxes")
Q=load("check-bb-g3-variable-shape-moving-bulk")
U,B,z,pt=M.U,M.B,M.z,M.pt
Q.pt=pt
Q.pt0=np.array(pt.subs(z,0)).astype(int)
Q.pt1=np.array(pt.diff(z)).astype(int)

class Local(B.Ring):
    def __init__(self,pol,sign):
        super().__init__(U.M.Model,Q.Engine(True))
        self.pol,self.sign=pol,sign
        self.packets=defaultdict(complex)
    def evaluate(self,terms,legs,lines,assign,ext,results):
        cc=self.colour(terms,lines,assign,ext)
        if cc is None:return
        w=U.C.weights(cc[1],3)[0]
        if not w:return
        raw=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,raw)
        for e,hh in raw.get(cc[1],{}).items():
            assert e in (self.E.c0,self.E.c1,self.E.zero_e)
            for h,a in hh.items():
                if h>1:continue
                for boxes in product(*self.pol):
                    v=a
                    d=int(e==self.E.c1)
                    for m,p in boxes:
                        v=np.tensordot(v,p,axes=(0,0))
                        d+=m
                    if v:
                        for k,c in self.sign:self.packets[h,d+k]+=w*v*c

def run(job):
    name,ext,pol,tags,sign=job
    Group=Local(pol,sign)
    for _,src,seq in U.assignments(ext,tags,3,len(tags)==2):
        Group.run(src,seq,ext,order=3)
    po,hat=[S.expand(sum(U.L.num(a)*z**d for (h,d),a in Group.packets.items() if h==j))
            for j in (0,1)]
    return name,po,-2*hat

def direct(job,at,pol):
    name,ext,_,_,tags,sgn=job
    geom=np.array(pt.subs(z,at)).astype(int)
    exact=U.Local(geom,pol,sgn)
    for _,src,seq in U.assignments(ext,tags,3,len(tags)==2):
        exact.run(src,seq,ext,order=3)
    return U.L.num(exact.pole),U.L.num(exact.hat_finite)

def main():
    jobs=list(M.packets())
    with ProcessPoolExecutor(3) as pool:
        rows=list(pool.map(run,jobs))
    prior=json.loads((H/"out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json").read_text())
    fixed=next(x for x in prior["rows"] if x["gluino_spin"]==2 and x["vector_unit_component"]==1)
    for name,po,hat in rows:
        pre=list(map(S.sympify,fixed["full_groups"]["upper/"+name]))
        assert po.subs(z,2)==pre[0] and hat.subs(z,2)==pre[2],(name,po,hat,pre)
        print(name,po,hat,flush=True)
    U.geometry=lambda _: (tuple(map(tuple,np.array(pt.subs(z,-1)).astype(int))),(0,1,0,0))
    check=next(a for a in U.cases(2) if a[0]=="vary_vector_antifield_to_minus")
    vals=direct(check,-1,check[3])
    check_row=next(x for x in rows if x[0]==check[0])
    assert tuple(x.subs(z,-1) for x in check_row[1:])==vals
    upper=[S.expand(sum(x[j] for x in rows)) for j in (1,2)]
    lower=json.loads((H/"out/bb-g3-variable-shape-lower.json").read_text())
    bulk=json.loads((H/"out/bb-g3-variable-shape-moving-bulk.json").read_text())
    fixed_bulk=json.loads((H/"out/bb-g3-variable-shape-fixed-bulk.json").read_text())
    lower_and_bulk=[S.sympify(lower["total"][j])+S.sympify(bulk["total"][j]) for j in (0,2)]
    lower_and_bulk[0]+=S.sympify(fixed_bulk["quadratic_bulk_pole_polarization_matrix"][1])
    total=list(map(S.expand,(upper[0]+lower_and_bulk[0],upper[1]+lower_and_bulk[1])))
    assert total==[0,7*S.I],total
    out={"upper":{key:[str(a),str(b)] for key,a,b in rows},
         "upper_total":list(map(str,upper)),"lower_and_bulk":list(map(str,lower_and_bulk)),
         "total_pole_hat":list(map(str,total)),
         "all_seven_compare_to_fixed_z2":True,
         "fresh_check":{"packet":check[0],"z":-1,"values":list(map(str,vals))}}
    (H/"out/bb-g3-variable-shape-upper-local.json").write_text(json.dumps(out,indent=2)+"\n")
    print("TOTAL",total,flush=True)

if __name__=="__main__":
    main()
