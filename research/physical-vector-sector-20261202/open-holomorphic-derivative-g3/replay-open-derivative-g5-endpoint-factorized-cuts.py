#!/usr/bin/env python3
"""Factorized barred cycle replay preserving the marked external source leg."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations,permutations,product
from pathlib import Path
from math import prod
import json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
E=SourceFileLoader("endcuts",str(H/"replay-open-derivative-g5-source-endpoint-ward-cuts.py")).load_module()
F=E.load("replay-open-derivative-g5-ordinary-vector-lower-local")
Z=F.Z

class Endpoint(F.Payload):
    def __init__(self,hats=False):
        super().__init__(5)
        self.hats=hats
        self.mom,self.pol,self.ct=E.W.C.settings(5,False)
    @lru_cache(None)
    def colour(self,t,a,b,other,es):
        assert len(t.slots)==len(other)+2
        mat=np.zeros((3,3),dtype=np.int64)
        for i,j in product(range(1,4),repeat=2):
            v=dict(zip(other,[self.ct[k+2] for k in es]));v.update({a:i,b:j})
            mat[i-1,j-1]=E.A.color_factor(t,tuple(v[k] for k in range(len(t.slots))),self.ct[:2])
        return mat
    @lru_cache(None)
    def local(self,ts,es,pin,pout,source):
        # All polarizations, colors and momenta are exact Gaussian dyadics.
        # Four-dimensional maximal cuts need only the all-barred numerator.
        dim=5 if self.hats else 4
        out=defaultdict(lambda:np.zeros((3*dim,3*dim),complex))
        for t in ts:
            if not self.hats and (t.hat_mom or any(s.hat for s in t.slots)):continue
            for a,b in permutations(range(len(t.slots)),2):
                if t.slots[a].f!="V" or t.slots[b].f!="V":continue
                other=tuple(j for j in range(len(t.slots)) if j not in (a,b))
                if any(t.slots[j].hat for j in other) or any(j in other for j,_ in t.hat_mom):continue
                for ext in permutations(es):
                    if tuple(t.slots[j].f for j in other)!=tuple("L" if k==0 else "V" for k in ext):continue
                    color=self.colour(t,a,b,other,ext)
                    if not np.any(color):continue
                    packed=self.packed(t,a,b,other,ext)
                    sign=-1 if source else 1
                    momenta={j:(0,self.mom[k]) for j,k in zip(other,ext)}
                    momenta.update({a:(sign,sign*np.asarray(pin)),b:(-sign,-sign*np.asarray(pout))})
                    choices=[]
                    for j in t.mom_slots:
                        s,p=momenta[j]
                        choices.append([(Z,p)]+[(F.E[i],s*np.eye(4,dtype=int)[i]) for i in range(4) if s])
                    for v in product(*choices):
                        hatted=[momenta[j][0] for j,_ in t.hat_mom]
                        assert all(hatted)
                        ex=tuple(sum(t[0][i] for t in v)+(len(hatted) if i==4 else 0) for i in range(5))
                        z=packed
                        for _,p in reversed(v):z=np.tensordot(z,p,axes=(-1,0))
                        if np.any(z):
                            if self.hats:
                                mat=np.zeros((5,5),complex)
                                ia=4 if t.slots[a].hat else slice(0,4)
                                ib=4 if t.slots[b].hat else slice(0,4)
                                mat[ia,ib]=z*prod(hatted)
                            else:
                                mat=z
                            out[ex]+=np.kron(color,mat)
        return {e:x.T if source else x for e,x in out.items() if np.any(x)}

def main():
    parser=ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--swap-last-two-colors',action='store_true')
    args=parser.parse_args()
    folder=args.folder;output=args.output
    targets=json.loads((folder/"g5-rigid-only-box-routing.json").read_text())
    P=Endpoint()
    if args.swap_last_two_colors:
        P.ct=(*P.ct[:-2],P.ct[-1],P.ct[-2])
    sources={"linear-vector":tuple(E.linear_source("linear-vector").terms),
             "Euler-linear":tuple(E.linear_source("Euler-linear").terms),
             "Euler-cubic":tuple(E.explicit_source().terms),
             "rigid":tuple(t for t in E.W.C.vertices_and_source("rigid")[1].terms if t.order==1 and len(t.slots)==3)}
    rows=[]
    sums=defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    denominator_routes=0
    for w in ("cccc","ccq","cqc","qcc","qq"):
        for groups in F.groupings(tuple(range(1,5)),tuple(1 if i=="c" else 2 for i in w)):
            r=[(0,0,0,0)]
            for g in groups:r.append(tuple(map(int,P.mom[list(g)].sum(axis=0)+r[-1])))
            cuts=[(E.U.T.label(q),q) for q in combinations(r,4) if E.U.T.label(q) in targets]
            if not cuts:continue
            denominator_routes+=1
            bulk={Z:np.eye(12,dtype=np.complex128)}
            for j,(ch,g) in enumerate(zip(w,groups)):
                bulk=F.poly_chain(bulk,P.local(P.c if ch=="c" else P.q,g,r[j],r[j+1],False))
            polys={}
            for k,t in sources.items():
                source=P.local(t,(0,),r[0],r[-1],True)
                ans=F.poly_chain(source,bulk)
                polys[k]={e[:-1]:E.W.J.dyadic(z) for e,v in sorted(ans.items()) if (z:=np.trace(v)/2)}
            for e in set().union(*(p.keys() for p in polys.values())):
                assert sum(v.get(e,0) for k,v in polys.items() if k!="rigid")==polys["rigid"].get(e,0),(w,groups,e)
            for k,q in cuts:
                values={f:-E.U.coefficient(r,q,poly)/4 for f,poly in polys.items()}
                if any(values.values()):
                    rows.append([k,w,groups,r,q,{f:str(z) for f,z in values.items()}])
                    for f,z in values.items():sums[k][f]+=z
    report={}
    for k in targets:
        got={f:S.expand(sums[k][f]) for f in sources}
        archived=-S.sympify(targets[k]["literal_ward_coefficient"])
        report[k]={**{f:str(z) for f,z in got.items()},
                   "legacy_rigid_outgoing":str(archived),
                   "legacy_matches_fixed_color":bool(got["rigid"]==archived)}
    output.write_text(json.dumps({"external_color_tuple":P.ct,
                                  "denominator_routes":denominator_routes,"cases":report,"rows":rows},indent=1)+"\n")
    print(report,flush=True)

if __name__=="__main__":main()
