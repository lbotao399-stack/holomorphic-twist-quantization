#!/usr/bin/env python3
"""Ordinary one-loop incoming relative-derivative source with a gluino antifield."""
import argparse
import json
from pathlib import Path

import numpy as np
import sympy as S

W = __import__("replay-open-derivative-g2-incoming-two-vector")
A = __import__("replay-open-derivative-antifield-incoming")
B, M, P = W.B, W.M, W.P
EXT = [("D",0,"C"),("V",1,"D")]
B.PARITY["D"] = 0
B.HAS_AXIS["D"] = False


def vertex(j):
    """The barred cubic curvature term in the rigid gluino variation."""
    cv = M.CV
    z = np.array([[-1j*complex(((cv.GAMMA[m]*cv.GAMMA[n] -
                                cv.GAMMA[n]*cv.GAMMA[m])*cv.XI4/4)[j])*M.g
                   for n in range(4)] for m in range(4)])
    assert np.array_equal(z,-z.T)
    return B.Vertex("rigid_gluino_antifield",[
        B.Term([B.Slot("D","a"),B.Slot("V","b"),B.Slot("V","c")],
               z,colour=[("a","b","c")])],1)


def src(with_antifield, order, kind):
    a = A.relative_sources(with_antifield)[kind]
    return B.Vertex(a.name,[t for t in a.terms if t.order==order],0)


def project(j,mom,v,colors):
    families = []
    g3 = A.R.R.g3
    curv = vertex(j)
    if j == M.CV.L_MINUS:
        assert np.array_equal(curv.terms[0].tensor,A.rigid_vertex().terms[0].tensor)
        for kind in ("partial","connection"):
            families.append(("source antifield / "+kind,src(True,1,kind),[g3]))
    if np.any(curv.terms[0].tensor):
        for kind in ("partial","connection"):
            families.append(("ordinary rigid antifield / "+kind,src(False,1,kind),[curv]))
        families.extend(("triangle / "+"|".join(x.name for x in seq),src(False,0,"partial"),seq)
                        for seq in ([curv,g3],[g3,curv]))
    total = [S.S.Zero]*3
    records = {}
    for name,source,seq in families:
        barred = W.scalar_projection(source,seq,EXT,mom,(v,),colors)
        loc = W.Local(mom,(v,),colors)
        loc.run(source,seq,EXT,order=2)
        pole,hat = [P.number(x)/W.W.R.ANGULAR_SCALE for x in (loc.pole,loc.hat_finite)]
        assert S.expand(barred[0]-pole)==0,(name,barred,pole)
        r = [*barred,hat]
        records[name] = list(map(str,r))
        total = [S.expand(a+b) for a,b in zip(total,r)]
    return total,records


def euler(p,spin):
    """Barred free Euler derivative for the quadratic Majorana action."""
    return (S.I*sum((p[j]*M.CV.C4*g for j,g in enumerate(M.CV.GAMMA)),S.zeros(4)))[:,spin]


def run(out):
    q = (1,0,2,1)
    v = (1,0,0,0)
    labels = (1,2,2,1)
    colors = dict(zip("ABCD",labels))
    receipts=[]
    for p in ((2,1,0,-1),(1,-1,1,3)):
        amplitudes = [project(j,(p,q),v,colors) for j in range(4)]
        sewn = {}
        for spin in (2,3):
            ev = euler(p,spin)
            delta_v = M.QV_bar_spinor() @ np.eye(4,dtype=int)[spin]
            delta_f = P.number(delta_v @ M.f_part()[0].tensor @ p)
            assert S.expand(delta_f+P.number(M.KS)*ev[M.CV.L_MINUS])==0
            value = [S.expand(sum(ev[j]*amplitudes[j][0][k] for j in range(4))) for k in range(3)]
            sewn[str(spin)]={"euler_spinor":list(map(str,ev)),"term":list(map(str,value))}
            print(p,spin,list(map(str,value)),flush=True)
        receipts.append({"momenta_antifield_then_vector":[p,q],
            "colors_inputs_antifield_vector":labels,"vector_polarization":v,
            "unsewn": [{"component":j,"families":rs,"total":list(map(str,total))}
                       for j,(total,rs) in enumerate(amplitudes)],
            "sewn":sewn})
        out.write_text(json.dumps(receipts,indent=2)+"\n")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("output",type=Path)
    run(a.parse_args().output)
