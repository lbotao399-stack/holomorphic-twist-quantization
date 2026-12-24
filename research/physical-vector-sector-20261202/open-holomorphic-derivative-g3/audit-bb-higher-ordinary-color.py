#!/usr/bin/env python3
"""Faithful color probes and a graph census for ordinary contracted bb source terms."""
from collections import Counter,defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from math import prod
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
root=Path(__file__).resolve().parent
W=SourceFileLoader("ordinary_bb",str(root/"check-bb-g2-ordinary-two-field-ward.py")).load_module()
A,B,L,M=W.A,W.B,W.L,W.M
SYMBOLS="CDEG"
PROBES={
    2:((1,1),),
    3:((1,2,3),),
    4:((1,1,2,2),(1,2,1,2),(1,2,2,1)),
}
WORDS={2:((0,1),),3:((0,1,2),),4:((0,1,2,3),(0,1,3,2),(0,2,1,3))}

def structure(i,j,k):
    return (j-i)*(k-i)*(k-j)//2

def matrix(a):
    return S.Matrix(3,3,lambda i,j:structure(a,j+1,i+1))

def trace(t,w):
    x=S.eye(3)
    for i in w: x=x*matrix(t[i])
    return S.trace(x)

def tests():
    delta=lambda a,b:int(a==b)
    for a,b,c,d in product((1,2,3),repeat=4):
        assert trace((a,b,c,d),WORDS[4][0])==delta(a,b)*delta(c,d)+delta(a,d)*delta(b,c)
    p=S.Matrix([[trace(t,w) for w in WORDS[4]] for t in PROBES[4]])
    inv=S.Matrix([[1,-1,1],[1,1,-1],[-1,1,1]])/2
    assert p==S.Matrix([[1,1,0],[0,1,1],[1,0,1]]) and p.det()==2 and p.inv()==inv
    for n in (2,3):
        assert len(PROBES[n])==1 and trace(PROBES[n][0],WORDS[n][0])!=0
    return {n:S.Matrix([[trace(t,w) for w in WORDS[n]] for t in PROBES[n]]).inv()
            for n in range(2,5)}

@lru_cache(None)
def incidences(ck,n):
    fs,ds=ck
    exterior=set(SYMBOLS[:n])
    flags=Counter(sum(fs+ds,()))
    assert all(flags[v]==1 for v in exterior),(ck,exterior)
    internal=sorted(flags.keys()-exterior)
    assert all(flags[v]==2 for v in internal),(ck,exterior)
    links=tuple(map(set,fs+ds))
    seen={SYMBOLS[0]}
    for _ in links:
        for link in links:
            if link&seen:seen.update(link)
    assert seen==set(flags) and len(internal)==len(links),(ck,exterior)
    return tuple(internal)

@lru_cache(None)
def weights(ck,n):
    fs,ds=ck
    names=incidences(ck,n)
    ws=[]
    for colors in PROBES[n]:
        ans=0
        for trial in product((1,2,3),repeat=len(names)):
            val=dict(zip(SYMBOLS,colors))|dict(zip(names,trial))
            if all(val[a]==val[b] for a,b in ds):
                ans+=prod(structure(*(val[z] for z in row)) for row in fs)
        ws.append(ans)
    return tuple(ws)

def census(order):
    ff=A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    minus=B.Term([B.Slot("D","r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    fa=A.contract_source(M.product(M.f_part("A"),[minus],"curvature_times_antifield"))
    gg,gh=M.gaugino_gluon(),M.ghost_gluon()
    mix=M.mixing()
    plus,minus=(A.U.jrigid(j) for j in (0,1))
    vdd=L.v_dd_vertex()
    gs=W.g3,W.g4
    candidates=(
        ("vector",ff,(),gs,("V",)*order),
        ("gluino-pair",ff,(gg,gg),(gg,*gs),("L","L")+("V",)*(order-2)),
        ("source-minus",fa,(),gs,("D",)+("V",)*(order-1)),
        ("bulk-plus",ff,(plus,),gs,("D",)+("V",)*(order-1)),
        ("bulk-minus",ff,(minus,),gs,("D",)+("V",)*(order-1)),
        ("vector-antifield",ff,(vdd,gg,mix),(gg,gh,*gs),("L","Vd")+("V",)*(order-2)),
        ("antighost",ff,(gh,gg,mix),(gg,gh,*gs),("L","cb")+("V",)*(order-2)),
    )
    for name,src,base,verts,kind in candidates:
        ext=[(f,j,SYMBOLS[j]) for j,f in enumerate(kind)]
        budget=order-sum(v.order for v in base)
        groups=set()
        for tail in L.sequences(verts,budget):
            if sum(v.order for v in tail)<=budget:
                groups.update(permutations(base+tuple(tail)))
        for seq in sorted(groups,key=lambda t:tuple(v.name for v in t)):
            before=order-sum(v.order for v in seq)
            # These current vertices have a fixed valence throughout each vertex family.
            shell=tuple(len(v.terms[0].slots)-2 for v in seq)
            assert all(all(len(t.slots)==k+2 for t in v.terms) for k,v in zip(shell,seq))
            selected=[t for t in src.terms if t.order==before and len(t.slots)-2+sum(shell)==order]
            if selected:
                yield name,B.Vertex(src.name,selected,0),seq,ext

class Count(B.Ring):
    def __init__(self,ext):
        super().__init__(M.Model,B.Engine(len(ext),0))
        self.n=len(ext)
        self.tally=Counter()
        self.keys=set()
    def evaluate(self,terms,legs,lines,assign,ext,results):
        self.tally["Wick"]+=1
        item=self.colour(terms,lines,assign,ext)
        if item is None:
            self.tally["antisymmetric_zero"]+=1
            return
        ck=item[1]
        self.keys.add(ck)
        w=weights(ck,self.n)
        if not any(w):self.tally["zero_trace_coefficients"]+=1
        self.tally["connected_one_cycle"]+=1

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--order",type=int,choices=(2,3,4),required=True)
    p.add_argument("destination",type=Path)
    args=p.parse_args()
    allinv=tests()
    out=defaultdict(Counter)
    words=defaultdict(set)
    for name,src,seq,ext in census(args.order):
        r=Count(ext)
        r.run(src,seq,ext,order=args.order)
        out[name]["ordered_sequences"]+=1
        out[name].update(r.tally)
        words[name]|=r.keys
    for name,w in words.items():
        out[name]["distinct_color_keys"]=len(w)
    # Store each exact trace coefficient, not its group-specific delta-tensor image.
    rows={name:{"counts":dict(out[name]),"trace_coefficients":[[k,[str(v) for v in
                    allinv[args.order]*S.Matrix(weights(k,args.order))]] for k in sorted(words[name])] }
                    for name in out}
    args.destination.parent.mkdir(parents=True,exist_ok=True)
    args.destination.write_text(json.dumps(rows,indent=2)+"\n")
    print("SU(2) trace identity: all 81 tuples",flush=True)
    for name in out:print(name,dict(out[name]),flush=True)

if __name__=="__main__":
    main()
