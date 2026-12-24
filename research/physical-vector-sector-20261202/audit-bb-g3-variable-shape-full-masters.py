#!/usr/bin/env python3
"""Cross-check separate targeted box and triangle replays against full reduction."""
from pathlib import Path
from itertools import combinations, permutations
import json
import sympy as S
H=Path(__file__).resolve().parent
z=S.Symbol("z")
root=H/"out"
load=lambda f:json.loads((root/("bb-g3-variable-shape-"+f+".json")).read_text())
sq={2:"q",5:"p",7:"pq",z*z+6:"r",z*z+2*z+15:"pr",z*z+10:"qr",z*z+2*z+19:"pqr"}
def key(t,dim):
    E=list(combinations(range(dim),2))
    signs={frozenset(e):sq[S.sympify(s)] for e,s in zip(E,t)}
    seq=min(tuple(signs[frozenset((p[i],p[j]))] for i,j in E) for p in permutations(range(dim)))
    return ("box_" if dim==4 else "triangle_")+"_".join(seq)
def main():
    full=load("upper-full")
    previous_boxes=load("upper-boxes")
    previous_triangles=load("upper-triangles")
    N=[0,0]
    for name,group in full.items():
        new=group["barred"]
        old=dict((key(a,4),S.sympify(x)) for a,x in previous_boxes["packets"][name])
        actual={k:S.sympify(v) for k,v in new.items() if k.startswith("box_")}
        for k in set(actual)|set(old):
            assert S.cancel(actual.get(k,0)-old.get(k,0))==0,(name,k)
            N[0]+=1
        for name0,t in previous_triangles["targets"].items():
            a=key(t,3)
            x=sum(S.sympify(v) for k,v in previous_triangles["packets"][name].items() if k.startswith(name0+"_from_"))
            assert S.cancel(x-S.sympify(new.get(a,0)))==0,(name,a)
            N[1]+=1
    print("Independent targeted checks on variable shape: box",N[0],"triangle",N[1])
if __name__=="__main__":main()
