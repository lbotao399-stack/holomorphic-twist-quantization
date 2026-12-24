#!/usr/bin/env python3
"""Compare preprojected exterior axes to a full Wick tensor at all three sewings."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path

H=Path(__file__).resolve().parent
M=SourceFileLoader("pair_lower",str(H/"replay-open-derivative-g4-ordinary-gluino-pair-lower.py")).load_module()
B=M.B
Base=M.Ring

class Audit(Base):
    checked=0
    def __init__(self,*a,**kw):
        super().__init__(*a,**kw)
        self.local_checks=0

    def evaluate(self,terms,legs,lines,assign,ext,results):
        if self.local_checks<2:
            self.compare(terms,legs,lines,assign,ext)
        return super().evaluate(terms,legs,lines,assign,ext,results)

    def compare(self,terms,legs,lines,assign,ext):
        if any((j,k) in assign for j,t in enumerate(terms) for k,_ in t.hat_mom):return
        col=self.colour(terms,lines,assign,ext)
        if col is None or not M.V.R.col(col[1],self.ct):return
        pp=tuple(self.packed(t,tuple(sorted((j,ext[k][1]) for (v,j),k in assign.items()
                                          if v==i and ext[k][0]=="V")))
                 for i,t in enumerate(terms))
        ee=tuple(("X" if f=="V" else f,j,c) for f,j,c in ext)
        fast=defaultdict(lambda:defaultdict(dict))
        slow=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,pp,legs,lines,assign,ee,fast)
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,slow)
        f,s=fast.get(col[1],{}),slow.get(col[1],{})
        spin=M.P.Q.Two.spin
        for e in f.keys()|s.keys():
            ff,ss=f.get(e,{}),s.get(e,{})
            for k in ff.keys()|ss.keys():
                a=spin(self,ff.get(k,0),ext,True)
                b=spin(self,ss.get(k,0),ext,False)
                assert a==b,(ext,e,k,a,b)
        self.local_checks+=1
        Audit.checked+=1

if __name__=="__main__":
    M.Ring=Audit
    # Include a quartic ordinary vertex, a cubic source with a cubic
    # gauge vertex, and a quartic source. All sewing placements replay.
    for s in (1,2,3):
        for part,p,w in (("partial",0,"ffq"),("partial",1,"ffc"),("connection",2,"ff")):
            M.compute((4,f"slot-{s}/{part}",p,w,"raw"))
    assert Audit.checked==18
    print("Exact full exterior tensor vs compressed projections:",Audit.checked)
