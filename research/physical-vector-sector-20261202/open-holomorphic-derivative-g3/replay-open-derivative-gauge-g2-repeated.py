#!/usr/bin/env python3
"""Massless repeated-route gauge outgoing triangle through epsilon^0."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from math import lcm,prod
from pathlib import Path
import numpy as np
import sympy as S

from replay_outgoing_charged import gauge_full, MD, B, L, R
import importlib.util
_here=Path(__file__).resolve().parent
_spec=importlib.util.spec_from_file_location("rigid_g2",_here/"replay-open-derivative-rigid-g2-bubbles.py")
_rigid=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_rigid)
EXT,moments=_rigid.EXT,_rigid.moments

def quadrature(points, fun):
    mat=S.Matrix([[x**k for x in points] for k in range(6)])
    sol=mat.inv()*S.Matrix([fun(k) for k in range(6)])
    assert all(sum(w*x**k for x,w in zip(points,sol))==fun(k) for k in range(6))
    return tuple(Q(w) for w in sol)


class Repeated(B.Engine):
    def setup(self, interior_leg, x, weights, mode):
        self.shift=[0.,0.]
        self.shift[interior_leg]=float(x)
        self.var=float(x*(1-x))
        self.idx=interior_leg
        self.flat,self.log,self.inv=weights
        self.mode=mode

    def momvec(self,mom,axis):
        a,c=mom
        return super().momvec((a,[u-a*v for u,v in zip(c,self.shift)]),axis)

    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})

    def uv(self,tensor,hat_rank):
        out={}
        for (m,k,e),a in tensor.t.items():
            rank=sum(k)+hat_rank
            assert m==3 and rank+sum(e)<=5, (m,rank,e)
            if rank%2 or any(i%2 for i in k):
                continue
            mult=prod(B.dfact(j-1) for j in k)
            if self.mode in ("reciprocal","endpoint"):
                if rank==0:
                    out[e]=out.get(e,0)+self.inv*a
                continue
            if rank==0:
                continue
            if rank==2:
                w=self.flat if self.mode=="residue" else self.log
                assert w%2==0
                out[e]=out.get(e,0)+mult*(w//2)*a
            elif rank==4:
                w=self.flat if self.mode=="residue" else self.flat+self.log
                assert w%4==0
                for mu in range(4):
                    exp=list(e);exp[4*self.idx+mu]+=2;exp=tuple(exp)
                    out[exp]=out.get(exp,0)-mult*(w//4)*self.var*a
            else:
                raise AssertionError(rank)
        return out


class Ring(B.Ring):
    def __init__(self, eng, mode, points):
        super().__init__(MD.Model,eng)
        self.mode=mode
        self.store={}
        self.data={}
        for bulk in (1,2):
            # x is the combined weight of the single nonzero route.
            # Two coincident propagators give a simplex fiber of length x
            # if bulk=1, and length 1-x if bulk=2.
            delta=1 if bulk==1 else 0
            flat=lambda k: Q(1,k+2) if delta else Q(1,k+1)-Q(1,k+2)
            log=lambda k: moments(k+1) if delta else moments(k)-moments(k+1)
            inv=lambda k: (sum(Q(1,j) for j in range(1,k+1)) * -1 if delta
                           else Q(1,k) if k else Q(0))
            self.data[bulk]=tuple(quadrature(points,f) for f in (flat,log,inv))
        self.scale=4*lcm(*(w.denominator for row in self.data.values() for col in row for w in col))
        self.points=points

    def evaluate(self,terms,legs,lines,assign,externals,results):
        assert len(terms)==3
        label=tuple(t.name for t in terms),tuple(sorted((EXT[e][0]+str(e),v) for (v,_),e in assign.items()))
        (vertex,leg),=[(v,e) for (v,_),e in assign.items() if v>0]
        assert leg==0 and terms[vertex].name.startswith("gg")
        rows=self.store.setdefault(label,defaultdict(lambda:defaultdict(dict)))
        if self.mode=="endpoint":
            x=int(vertex==1)
            self.E.setup(leg,Q(x),(0,0,self.scale),self.mode)
            super().evaluate(terms,legs,lines,assign,externals,rows)
        else:
            for x,*w in zip(self.points,*self.data[vertex]):
                self.E.setup(leg,x,tuple(int(t*self.scale) for t in w),self.mode)
                super().evaluate(terms,legs,lines,assign,externals,rows)


def run(method,mode):
    data={}
    src=gauge_full()
    for v in R.R.ORD:
        if v.order!=1: continue
        for seq in ([v,MD.mixing()],[MD.mixing(),v]):
            if method=="taylor":
                R.enable_scaled_angular()
                ring=L.P.PDRing(MD.Model,B.Engine(2,3))
            else:
                nodes=("0","1/8","1/4","1/2","3/4","1") if method=="boundary" else ("1/16","3/16","7/16","9/16","13/16","15/16")
                ring=Ring(Repeated(2,5),mode,tuple(map(Q,nodes)))
                def exact_number(z):
                    z=complex(z)
                    return (S.Rational(z.real)+S.I*S.Rational(z.imag))/ring.scale
                L.num=exact_number
            ring.run(src,seq,EXT,order=2)
            for key,row in L.store_to_polys(ring.store,EXT).items():
                if mode!="residue":
                    row={c:a["pole"] for c,a in row.items() if a["pole"]!="0"}
                if row:
                    data["|".join(w.name for w in seq)+" :: "+key]=row
    return data


def main():
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    a=p.parse_args()
    modes=("residue","constant","reciprocal","endpoint")
    results={mode:run("boundary",mode) for mode in modes}
    for mode,data in results.items():
        assert run("interior",mode)==data, mode
    assert run("taylor","residue")==results["residue"]
    assert not results["endpoint"], results["endpoint"]
    a.output.write_text(json.dumps(results,indent=1)+"\n")
    print({m:(len(d),sum(map(len,d.values()))) for m,d in results.items()})


if __name__=="__main__":
    main()
