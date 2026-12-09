#!/usr/bin/env python3
"""Check the exterior-axis ordering against uncompressed mixed Wick tensors."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import numpy as np

H=Path(__file__).resolve().parent
W=SourceFileLoader("mixed_lower",str(H/"replay-open-derivative-g4-ordinary-mixed-lower.py")).load_module()
B=W.B
counts=[]

class Uncompressed(W.Pair):
    def evaluate(self,terms,legs,lines,assign,ext,res):
        if len(counts) and counts[-1]>=3:return
        if any((i,j) in assign for i,t in enumerate(terms) for j,_ in t.hat_mom):return
        col=self.colour(terms,lines,assign,ext)
        if col is None or not W.V.R.col(col[1],self.cs):return
        fast=defaultdict(lambda:defaultdict(dict))
        slow=defaultdict(lambda:defaultdict(dict))
        ee=[("Xd" if f=="Vd" else "X" if f=="V" else f,j,c) for f,j,c in ext]
        B.Ring.evaluate(self,self.projected(terms,assign),legs,lines,assign,ee,fast)
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,slow)
        x,y=fast.get(col[1],{}),slow.get(col[1],{})
        tested=False
        for k in x.keys()|y.keys():
            xx,yy=x.get(k,{}),y.get(k,{})
            for h in xx.keys()|yy.keys():
                a,b=xx.get(h,0),yy.get(h,0)
                if np.ndim(a):
                    a=np.tensordot(a,self.pol[0],axes=(0,0))
                actual=np.ndim(b)
                if actual:
                    for f,i,c in ext:
                        if f in ("L","V","Vd"):
                            b=np.tensordot(b,self.pol[i],axes=(0,0))
                assert a==b,(ext,k,h,a,b)
                tested|=a!=0
        counts[-1]+=int(tested)

def main():
    W.Pair=Uncompressed
    for ch,slot,word in (("vector-antifield",1,"dmfv/partial"),
                         ("vector-antifield",2,"dcmf/connection"),
                         ("vector-antifield",3,"dmf/partial"),
                         ("antighost",1,"cmf/connection"),
                         ("antighost",3,"ccmf/connection")):
        counts.append(0)
        W.raw(4,ch,slot,False,word)
        assert counts[-1]==3,(ch,slot,word,counts[-1])
        print(ch,slot,word,counts[-1],flush=True)

if __name__=="__main__":main()
