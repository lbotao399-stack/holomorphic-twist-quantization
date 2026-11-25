"""Stage 16: the OTHER two-loop graph with three cubic vertices -- the kite with the operator at a vertex of degree two.

    O = R(p0) X_0(a_0) X_1(a_1),   vertices v_0, v_1, v_2,
    edges  e_0: X_0 -- v_0,  e_1: X_1 -- v_1,  f: v_0 -- v_1,  h_0: v_0 -- v_2,  h_1: v_1 -- v_2,   one external leg at v_2.
It is the same abstract graph as the two-loop fan (K_4 minus an edge) with the operator at the other kind of
vertex; it would map two letters to ONE letter with four derivatives.  Same engine and rules as fan_wick.py.

Result of the exact Wick contraction (all 16 input words, each of the five positions of the heat kernel):
  (i)  W_c = 0 identically, already at generic loop momenta, before any integration.  The individual
       contractions are not zero: the two orientations of the closed line around the triangle (v_0, v_1, v_2)
       cancel, separately for the gauge loop and for each matter loop (the list for the word b b is saved).
  (ii) independently of (i): after the Gaussian integral over the loop momenta the holomorphic components are
       replaced by their mean values, the Kirchhoff currents, which for a single external leg are all
       proportional to the external momentum, and the universal form factor of the graph (a product of
       eps(k_e, k_e')) vanishes there.  (Checked as well: W_c = 0 for parallel holomorphic momenta.)
So this graph contributes nothing to s_2: the two-loop supercharge is the fan graph alone.
"""
import sys, os, json, itertools, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fan_wick
from fan_wick import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))        # after the star import, which rebinds HERE


class Kite(Fan):
    def __init__(self, a0, a1, m, T):
        sub = lambda x, y: add4(x, neg(y))
        g0, g1 = sub(a0, m), add4(a1, m)
        self.n, self.a = 1, [a0, a1]
        self.p0 = p0 = neg(add4(a0, a1))
        col = {p0: (3, 1), a0: (1, 11), a1: (11, 3), m: (12, 11), g0: (1, 12), g1: (12, 3)}
        assert len(col) == 6 and len(set(col) | {neg(k) for k in col}) == 12, "momenta must be distinct"
        col.update({neg(k): (j_, i_) for k, (i_, j_) in list(col.items())})
        h = self.h = Hol(col, NF_)
        S, md, N = h.S, h.md, h.NFH
        self.N = N
        Gc = h.gauge_cubic()
        S3 = h.lin([T.xg[x] for x in GN], [Gc[x] for x in GN])
        for side in "LR":
            for i in range(NF_):
                Mc = h.matter_cubic(i, i, side)
                S3 = h.add(S3, h.lin([T.norm[side] * T.xm[side][x] for x in MN], [Mc[x] for x in MN]))
        self.S2 = h.kinetic()
        self.I = h.add(S3, S.scale(gq(LAM), h.add(h.W1(0, 0, 0), S.scale(gq(-1), h.W2(0, 0, 0)))))
        self.mom = {"e0": a0, "e1": a1, "f": m, "h0": g0, "h1": g1}
        self.cls = {}
        for lab, k in list(self.mom.items()) + [("x0", p0)]:
            self.cls[md.idx[k]] = self.cls[md.idx[neg(k)]] = lab
        self.Qcols = {}
        for g in range(S.n):
            img = bracket(S, self.S2, {(g,): gq(1)})
            self.Qcols[g] = {mono[0]: cf for mono, cf in img.items()}
        self.G = self.solve_G([a0, m, g0])
        self.edges = list(self.mom)
        self.ops = {lab: self.edge_ops(self.mom[lab]) for lab in self.edges}
        self.Iv = [self.restrict(["e0", "f", "h0"]), self.restrict(["e1", "f", "h1"]), self.restrict(["h0", "h1", "x0"])]
        self.steps = [["e0"], ["e1", "f"], ["h0", "h1"]]

    def amplitude(self, O, marked):
        S, nn = self.h.S, self.h.md.n
        F, done = O, set()
        for Iv, labs in zip(self.Iv, self.steps):
            F = S.mul(F, Iv)
            for lab in labs:
                D0, dP = self.ops[lab]
                F = D0(F) if lab == marked else dP(F)
                done.add(lab)
            F = {mo: cf for mo, cf in F.items() if not any(self.cls[g // nn] in done for g in mo)}
            if not F:
                return {}
        return {mo: cf for mo, cf in F.items() if all(self.cls[g // nn] == "x0" for g in mo)}


def run(a0, a1, m, T):
    k = Kite(a0, a1, m, T)
    out = {}
    for word in itertools.product(LETTERS, repeat=2):
        O = k.operator(word)
        if O is None:
            continue
        res = {}
        for marked in k.edges:
            W = k.amplitude(O, marked)
            res[marked] = {k.word_of(mo): repr(cf) for mo, cf in W.items()}
        if any(res.values()):
            out[" ".join(word)] = res
    return out


def breakdown(k, word, marked):
    """the individual contributions to the last contraction, to exhibit the cancellation"""
    S, nn, N = k.h.S, k.h.md.n, k.N
    nm = lambda g: ("f%d" % (g % nn) if g % nn < N else "a%d" % (g % nn - N)) + "[" + k.cls[g // nn] + "]"
    F, done, out = k.operator(word), set(), []
    for si, (Iv, labs) in enumerate(zip(k.Iv, k.steps)):
        F = S.mul(F, Iv)
        for lab in labs:
            D0, dP = k.ops[lab]
            if si == 2 and lab == "h1":
                for mo, cf in F.items():
                    for m2, c2 in (D0 if lab == marked else dP)({mo: cf}).items():
                        out.append({"from": " ".join(nm(g) for g in mo), "to": " ".join(nm(g) for g in m2), "coefficient": repr(c2)})
            F = D0(F) if lab == marked else dP(F)
            done.add(lab)
        F = {mo: cf for mo, cf in F.items() if not any(k.cls[g // nn] in done for g in mo)}
    return out, F


if __name__ == "__main__":
    T = Theory(1, "adjoint")
    t0, log = time.time(), {}
    gen_ok = True
    for ci in (0, 1):
        gen = run(CFG[ci][0], CFG[ci][1], CFG[ci][2], T)
        gen_ok = gen_ok and not gen
        print(f"generic configuration {ci}: non-zero words", sorted(gen), f"[{time.time() - t0:.0f}s]", flush=True)
    par_ok = True
    for K, (s0, s1, s2) in [((Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(1), Fr(3), Fr(1, 3))),
                            ((Fr(-1, 3), Fr(4, 7), Fr(2, 9), Fr(-3, 5)), (Fr(2), Fr(-5), Fr(7, 4)))]:
        sc = lambda s: tuple(s * x for x in K)
        par = run(sc(s0), sc(s1), sc(s2), T)
        par_ok = par_ok and not par
        print("parallel configuration: non-zero words", sorted(par), f"[{time.time() - t0:.0f}s]", flush=True)
    k = Kite(CFG[0][0], CFG[0][1], CFG[0][2], T)
    terms, final = breakdown(k, ("b", "b"), "e0")
    log["(i) kite with the operator at a vertex of degree two: all five numerators vanish identically, all 16 input words, two generic momentum configurations"] = gen_ok
    log["(ii) the same for parallel holomorphic momenta (two configurations)"] = par_ok
    log["word b b, heat kernel on e0: number of non-zero individual contributions to the last contraction"] = len(terms)
    log["word b b, heat kernel on e0: their sum"] = repr(final) if final else "0"
    log["word b b, heat kernel on e0: the individual contributions (f = field, a = antifield, index = component; 0-3 gauge, 4-7 and 8-11 matter)"] = terms
    for k_, v in log.items():
        if not isinstance(v, list):
            print(k_, ":", v)
    json.dump(log, open(os.path.join(OUTDIR, "kite_wick.json"), "w"), indent=1, default=str)
