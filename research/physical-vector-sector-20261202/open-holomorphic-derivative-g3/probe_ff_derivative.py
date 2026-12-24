#!/usr/bin/env python3
"""Specialized UV replay, retaining the two independent vector momentum scales."""
from collections import defaultdict
import json
from itertools import product
import numpy as np
import run_ff_derivative as R
import replay_ff_derivative as V

S, L, B = V.S, R.L, R.B
p_dir = L.MINV[:, 1]
v_dir = L.MINV[:, 0]
assert (p_dir @ p_dir) == 0

class Probe(B.Engine):
    def momvec(self, mom, axis):
        loop, ext = mom
        d = super().momvec((loop, [0]*self.NE), axis).t
        for j,c in enumerate(ext):
            if c:
                e = [0]*(4*self.NE)
                e[4*j] = 1
                d[(0, self.zero_k, tuple(e))] = c*p_dir
        return B.PT([axis],d)

    def inv_sq(self, mom):
        loop, ext = mom
        # Each step of the geometric series contributes an additional
        # denominator k^2, as well as one factor 2 loop k.P. The first
        # key is the inverse-denominator power, not a numerator tag.
        lin = {}
        for j,c in enumerate(ext):
            if not c:
                continue
            for i,v in enumerate(p_dir):
                if not v:
                    continue
                k,e = [0]*4, [0]*(4*self.NE)
                k[i],e[4*j] = 1,1
                lin[(1,tuple(k),tuple(e))] = np.array(2*loop*c*v)
        res = term = B.PT([], {(1,self.zero_k,self.zero_e): np.array(1.)})
        for _ in range(self.EMAX):
            term = self.scale(self.mul(term, B.PT([],lin)), -1)
            res = B.PT([],res.t | term.t)
        return res

def eps(seq):
    if len(set(seq)) != 3:
        return 0
    return (-1)**sum(seq[i]>seq[j] for i in range(3) for j in range(i+1,3))

def su2(ck, values):
    fs,ds=ck
    if any(values[a]!=values[b] for a,b in ds):
        return 0
    ns = sorted({x for f in fs for x in f if x not in values})
    return sum(S.prod(eps([d[x] for x in f]) for f in fs)
               for p in product(range(3),repeat=len(ns))
               for d in [values|dict(zip(ns,p))])

def specialized(row):
    R.enable_scaled_angular()
    Probe.uv = R.uv_scaled
    ext = [("L",(0,0,0),"C"), ("V",(0,1,0),"D"), ("V",(0,0,1),"E")]
    exponents = {(0,0,0,0,n,0,0,0,2-n,0,0,0):(n,2-n) for n in (0,1,2)}
    amps = defaultdict(lambda: defaultdict(lambda: S.S.Zero))
    graphs = defaultdict(lambda: S.S.Zero)
    for seq in L.sequences(R.R.ORD,3):
        if sum(v.order for v in seq)>3:
            continue
        ring=L.P.PDRing(R.MD.Model,Probe(3,2))
        ring.run(row,seq,ext,order=3)
        for (names, ext_pos), data in ring.store.items():
            for ck, coeffs in data.items():
                for ee, degrees in exponents.items():
                    if ee not in coeffs:
                        continue
                    r = coeffs[ee]
                    assert 0 not in r or np.max(np.abs(r[0])) == 0
                    if 1 in r:
                        value = L.num(-2 * (v_dir @ r[1][2] @ v_dir))
                        if value:
                            amps[degrees][ck] += value
                            if degrees == (1,1):
                                graphs[(tuple(v.name for v in seq), names, ext_pos, ck)] += value
    return {d:{ck:v for ck,v in a.items() if v} for d,a in amps.items()}, {k:v for k,v in graphs.items() if v}

def main(kinds):
    m = S.sympify("Lb0_0*Vp1_0*Vp2_0*pp1_1*pp2_1")
    config = dict(zip("ABCDE",(0,1,2,2,2)))
    for kind in kinds:
        row,_ = R.sources("A",kind,0)
        all_amps, graphs = specialized(row)
        amps = all_amps[1,1]
        totals = {d:sum(x*su2(c,config) for c,x in a.items()) for d,a in all_amps.items()}
        assert totals == ({(2,0):-1,(1,1):2,(0,2):-1} if kind == "connection" else {(2,0):1,(1,1):2,(0,2):1})
        total = totals[1,1]
        print(kind, len(amps), totals, flush=True)
        (L.OUT/f"probe-{kind}-powers.json").write_text(json.dumps(
            [[list(d), {L.ck_json(c):str(x) for c,x in a.items()}] for d,a in sorted(all_amps.items())])+"\n")
        if kind == "connection":
            full = V.polys(V.load(3,"connection-exterior","A","connection"))
            inn = V.polys(V.load(3,"connection-interior","A","connection"))
            for c,x in inn.items():
                full[c] = full.get(c,0)+x
            assert {c:a.coeff(m) for c,a in full.items() if a.coeff(m)} == amps
            assert total == 2
        if kind == "partial":
            assert total == 2
            hist = defaultdict(lambda: S.S.Zero)
            for (seq, names, positions, colors), value in graphs.items():
                hist[(tuple(sorted(seq)), names[0])] += value*su2(colors,config)
            print("Partial-derivative family coefficients:", {k:v for k,v in hist.items() if v}, flush=True)
        (L.OUT/f"probe-{kind}-graphs.json").write_text(json.dumps([[k,str(v)] for k,v in graphs.items()])+"\n")
        (L.OUT/f"probe-{kind}.json").write_text(json.dumps({L.ck_json(c):str(x) for c,x in amps.items()})+"\n")

if __name__=="__main__":
    import sys
    main(sys.argv[1:] or ("connection", "partial"))
