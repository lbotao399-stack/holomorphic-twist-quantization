#!/usr/bin/env python3
"""Unmarked rigid outgoing two-point Laurent amplitudes, literal transfer."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from math import lcm, prod
from pathlib import Path
import numpy as np
import sympy as S

from replay_outgoing_charged import rigid_full, MD, B, L, R
import importlib.util

_here = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("color", _here/"check-open-derivative-outgoing-pole.py")
_color = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_color)

EXT = [("L", 0, "C"), ("V", 1, "D")]


def moments(k):
    # integral x^k [-log(x(1-x))] over the unit interval
    harmonic = sum(Q(1, j) for j in range(1, k+2))
    return Q(1, (k+1)**2) + harmonic/(k+1)


def weights(points, fun):
    matrix = S.Matrix([[x**k for x in points] for k in range(4)])
    val = matrix.inv() * S.Matrix([fun(k) for k in range(4)])
    assert all(sum(w*x**k for x,w in zip(points,val)) == fun(k)
               for k in range(4))
    return tuple(Q(w) for w in val)


class ShiftedBubble(B.Engine):
    def setup(self, ext, x, flat, log, mode, scale):
        self.shift = [0., 0.]
        self.shift[ext] = float(x)
        self.var = float(x*(1-x))
        self.idx = ext
        self.flat = int(scale*flat)
        self.log = int(scale*log)
        self.mode = mode

    def momvec(self, mom, axis):
        sign, route = mom
        return super().momvec((sign, [p-sign*x for p,x in zip(route,self.shift)]), axis)

    def inv_sq(self, mom):
        return B.PT([], {(1,self.zero_k,self.zero_e): np.array(1.)})

    def uv(self, tensor, hats):
        result = {}
        for (m,k,e), coeff in tensor.t.items():
            rank = sum(k) + hats
            assert m == 2 and rank + sum(e) <= 3
            if rank % 2 or any(i%2 for i in k):
                continue
            if rank == 0:
                w = self.flat if self.mode=="residue" else self.log
                result[e] = result.get(e, 0) + w*coeff
            elif rank == 2:
                # Two Gaussian components give delta_ij/2 times Gamma(epsilon-1).
                # We scale by an even common multiple so w/2 is still exact.
                w = self.flat if self.mode=="residue" else self.flat+self.log
                assert w % 2 == 0
                for mu in range(4):
                    out = list(e)
                    out[4*self.idx+mu] += 2
                    out = tuple(out)
                    result[out] = result.get(out, 0) - (w//2)*self.var*coeff
            else:
                raise AssertionError(rank)
        return result


class Ring(B.Ring):
    def __init__(self, engine, points, mode):
        super().__init__(MD.Model, engine)
        self.mode = mode
        a = weights(points, lambda k:Q(1,k+1))
        b = weights(points, moments)
        self.scale = 2*lcm(*(w.denominator for w in (*a,*b)))
        self.q = tuple(zip(points, a, b))
        self.store = {}

    def evaluate(self, terms, legs, lines, assign, externals, results):
        assert len(terms) == 2
        bulk, = (e for (v,_),e in assign.items() if v == 1)
        label = tuple(v.name for v in terms), tuple(sorted((EXT[e][0]+str(e),v) for (v,_),e in assign.items()))
        results = self.store.setdefault(label, defaultdict(lambda:defaultdict(dict)))
        for x,wf,wl in self.q:
            self.E.setup(bulk, x, wf, wl, self.mode, self.scale)
            super().evaluate(terms, legs, lines, assign, externals, results)


def collect():
    src = rigid_full()
    vertices = R.R.ORD
    # The only g^2 1PI graphs are the cubic-cubic bubbles and the
    # quartic-source tadpole, which is scaleless. Other sequences cannot
    # satisfy the coupling or have an incompatible loop species.
    for v in vertices:
        if v.order == 1:
            yield src, v


def run(method, mode, fixed_x=None):
    data = {}
    for src,v in collect():
        if method == "taylor":
            R.enable_scaled_angular()
            ring = L.P.PDRing(MD.Model, B.Engine(2,3))
        else:
            points = tuple(map(Q,(0,"1/4","3/4",1))) if method=="boundary" else tuple(map(Q,("1/8","3/8","5/8","7/8")))
            ring = Ring(ShiftedBubble(2,3),points,mode)
            if fixed_x is not None:
                ring.q = ((fixed_x,Q(1),Q(0)),)
            def exact_number(z):
                r = complex(z)
                return (S.Rational(r.real)+S.I*S.Rational(r.imag))/ring.scale
            L.num = exact_number
        ring.run(src,[v],EXT,order=2)
        for key,row in L.store_to_polys(ring.store,EXT).items():
            if mode == "constant":
                row={c:a["pole"] for c,a in row.items() if a["pole"]!="0"}
            if row:
                data[v.name+" :: "+key]=row
    return data


def main():
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    a=p.parse_args()
    results = {m:run("boundary",m) for m in ("residue","constant")}
    for m,data in results.items():
        assert run("interior",m)==data, m
        if m=="residue":
            assert run("taylor",m)==data
    # The stripped ordinary pole density is exactly proportional to x(1-x):
    # four distinct points prove this coefficientwise (degree at most three).
    for x in map(Q, ("1/8","3/8","5/8","7/8")):
        density=run("interior","residue",fixed_x=x)
        assert density.keys()==results["residue"].keys()
        for graph, rows in density.items():
            ref=results["residue"][graph]
            assert rows.keys()==ref.keys()
            for color,row in rows.items():
                for kind,value in row.items():
                    assert S.sympify(value)==S.expand(6*x*(1-x)*S.sympify(ref[color][kind]))
    residues, = results["residue"].values()
    constants, = results["constant"].values()
    assert residues.keys()==constants.keys() and len(residues)==4
    assert all(row["fin"]=="0" for row in residues.values())
    assert all(S.sympify(constants[c]) == S.expand(S.Rational(5,3)*S.sympify(row["pole"]))
               for c,row in residues.items())
    q,p = L.LEGS[0]["p"], L.LEGS[1]["p"]
    spin,vec = L.LEGS[0]["L"], L.LEGS[1]["V"]
    tensor = S.I*q[0]*(q[1]*spin[2]-q[0]*spin[3])*(p[1]*vec[0]-p[0]*vec[1])/6
    sums = {L.ck_load(c): S.sympify(row["pole"]) for c,row in residues.items()}
    crossed = lambda c: tuple(tuple(tuple(dict(A="B",B="A").get(y,y) for y in f)
                                     for f in part) for part in c)
    from replay_ff_derivative import add_color, normal
    from collections import defaultdict as DD
    ordinary, exchanged = DD(lambda:S.S.Zero), DD(lambda:S.S.Zero)
    add_color(ordinary,sums)
    add_color(exchanged,{crossed(k):v for k,v in sums.items()})
    assert normal(exchanged) == {k:-v for k,v in normal(ordinary).items()}
    su2 = sum(_color.contract(k,dict(zip("ABCD",(1,2,1,2))))*v for k,v in sums.items())
    assert S.expand(su2+3*tensor)==0
    a.output.write_text(json.dumps(results,indent=1)+"\n")
    print({m:(len(d),sum(map(len,d.values()))) for m,d in results.items()})


if __name__=="__main__":
    main()
