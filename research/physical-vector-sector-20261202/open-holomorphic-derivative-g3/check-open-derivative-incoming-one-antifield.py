#!/usr/bin/env python3
"""Test the only non-scaleless one-exterior incoming antifield bubble."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
W=SourceFileLoader("two",str(HERE/"replay-open-derivative-g2-incoming-two-vector.py")).load_module()
M,B,L,P=W.M,W.B,W.L,W.P
B.HAS_AXIS["D"]=False
B.PARITY["D"]=0


def antifield_vertex(j):
 cv=M.CV
 tensor=np.array([[-1j*complex(((cv.GAMMA[a]*cv.GAMMA[b]-cv.GAMMA[b]*cv.GAMMA[a])*cv.XI4/4)[j])
                   for b in range(4)] for a in range(4)])
 assert np.array_equal(tensor,-tensor.T)
 return B.Vertex("curvature_antifield",[B.Term(
     [B.Slot("D","x"),B.Slot("V","y"),B.Slot("V","z")],tensor,
     colour=[("x","y","z")],name="curvature_antifield")],1)


def main():
 hol=[S.Matrix([s[0,j] for s in M.CV.SIG]) for j in range(2)]
 assert all(u.dot(v)==0 for u in hol for v in hol)
 src=W.coupled_source(0)
 ext=[("D",0,"C")]
 nonzero_raw=0
 for p in ((1,0,2,1),(2,1,3,-1)):
  for j in range(2):
   r=P.Raw((p,(0,0,0,0)),(),dict(zip("ABC",(1,2,3))))
   r.run(src,[antifield_vertex(j)],ext,order=1)
   for rt,table in r.rows.items():
    terms=[(k,P.number(v)) for k,v in table.items() if v]
    if not terms:continue
    nonzero_raw+=1
    assert P.F.reduce(rt,terms)==(0,0)
 assert nonzero_raw==2
 print("Zero holomorphic pairings; two nonzero raw contractions integrate to zero.")

if __name__=="__main__":
 main()
