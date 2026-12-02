#!/usr/bin/env python3
"""Ch3-5 (1): explicit one-loop BMHV evaluation on the non-BPS composite  W_a = tr( phibar nabla_{-adot} phi )  and on
O_a = s_0 W_a = -i sqrt2 tr( phibar nabla_{-adot} psi_- )  (adjoint chiral multiplet, Stage 26 Majorana model
stage26/mmodel.py, order g^2, W = Wbar = 0, Feynman gauge, engine conventions of Stage 25/26).
Both operators have zero evanescent closure (E_W = E_O = 0: phi, psi_- and V_- are projected along constant spinors /
four-dimensional), so  s_1 = LIM [Delta (x) .]  with the O(xi) bulk breaking Delta = s_d S_d (stage26 mvertices.DELTA_G).
Channels:  s_1 W  : (phibar, Psi), (Lambda, V), (Lambda, Psi)  emax 1     [O(xi)]
           s_1 O  : (Lambda, Lambda), (Lambda, Psi), (Psi, Psi)  emax 1    [O(xi^2)]  (every two-leg channel with
                    integer momentum count and J_L = -3/2; R excludes all of them, they are evaluated anyway)
           s_1 O  : (phibar, F)    emax 1,  (phibar, phibar) emax 2    [O(xi^2); O odd -> Delta insertion sign flipped]
-> out/nonbps_offshell.json"""
import sys, json, time, itertools
import numpy as np
import lib36 as L
sys.path.insert(0, str(L.ROOT / "stage26"))
import mmodel as MM     # noqa: E402
import mring as MR      # noqa: E402
import mvertices as MV  # noqa: E402
B, MD = L.B, L.MD
SIG = MD.SIG


def W_terms(a):
    """phibar^x (d_{-a} phi^x + g F_{xyz} V_{-a}^y phi^z),  d -> i p"""
    lin = MM.term([MM.SSlot("Sb", "x"), MM.SSlot("S", "y")], np.array([1j * SIG[mu][1, a] for mu in range(4)]),
                  mom=[1], col=[("d", "x", "y")], name=f"W{a}_lin")
    nl = MM.term([MM.SSlot("Sb", "x"), MM.SSlot("V", "y"), MM.SSlot("S", "z")],
                 np.array([MD.g * SIG[mu][1, a] for mu in range(4)]), col=[("x", "y", "z")], name=f"W{a}_nl", order=1)
    return [lin, nl]


def O_terms(a):
    out = []
    for T in W_terms(a):
        for j, s in enumerate(T.slots):
            for R in MM.R_of(s):
                if R.order == 0:
                    out += MM.substitute(T, j, R)
    return [t for t in out if np.abs(t.tensor).max() > 1e-12]


def delta_quartic():
    """four-field part of Delta = s_d S_d: linear variations of the quartic terms (scalar seagull, quartic gluon is
    phi-free) and nonlinear variations of the cubic terms (stage26 mmodel.R_* of order 1).  Needed for the bubble
    [Delta_4 (x) W] with both W legs in the loop; Stage 26 builds the cubic part only."""
    out = []
    for T in MV.SEA.terms:
        for j, s in enumerate(T.slots):
            for R in MM.R_of(s):
                if R.order == 0:
                    out += MM.substitute(T, j, R)
    for T in MV.CUBIC_G:
        for j, s in enumerate(T.slots):
            for R in MM.R_of(s):
                if R.order == 1:
                    out += MM.substitute(T, j, R)
    out = [t for t in out if len(t.slots) == 4 and np.abs(t.tensor).max() > 1e-14]
    return B.Vertex("Delta_4", [B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0)
                                for t in out], 2)


DELTA_4 = delta_quartic()


def seqs():
    out = [[DELTA_4]]
    for n in range(0, 2):
        for s in itertools.product(MV.ORD_G, repeat=n):
            s = list(s)
            for p in range(len(s) + 1):
                q = s[:p] + [MV.DELTA_G] + s[p:]
                if sum(v.order for v in q) <= 2:
                    out.append(q)
    return out


def run(X, ext, emax, sign):
    res = {}
    for s in seqs():
        eng = B.Engine(n_ext=len(ext), emax=emax)
        ring = P_RING(MD.Model, eng)
        ring.run(X, s, ext, order=2)
        for lab, ent in L.store_to_polys(ring.store, ext, sign).items():
            res["|".join(v.name for v in s) + " :: " + lab] = ent
    return res


class P_RING(MR.MRingT):
    def __init__(self, model, eng):
        super().__init__(model, eng)
        self.store = {}

    def evaluate(self, terms, legs, lines, assign, externals, results):
        names = tuple(t.name for t in terms)
        ext_pos = tuple(sorted((externals[ei][0] + str(ei), vi) for (vi, si), ei in assign.items()))
        sub = self.store.setdefault((names, ext_pos), __import__("collections").defaultdict(
            lambda: __import__("collections").defaultdict(dict)))
        super().evaluate(terms, legs, lines, assign, externals, sub)


if __name__ == "__main__":
    L.EXACT = False             # matter values carry sqrt(2): keep floating coefficients
    t0 = time.time()
    out = {}
    for a in (0, 1):
        W = B.Vertex("W", W_terms(a), 0)
        O = B.Vertex("O", O_terms(a), 0)
        out[f"W{a}_SbLP"] = run(W, [("Sb", 0, "C"), ("LP", 1, "D")], 1, 1)
        out[f"W{a}_LV"] = run(W, [("L", 0, "C"), ("V", 1, "D")], 1, 1)
        out[f"W{a}_LLP"] = run(W, [("L", 0, "C"), ("LP", 1, "D")], 1, 1)
        out[f"O{a}_LL"] = run(O, [("L", 0, "C"), ("L", 1, "D")], 1, -1)
        out[f"O{a}_LLP"] = run(O, [("L", 0, "C"), ("LP", 1, "D")], 1, -1)
        out[f"O{a}_LPLP"] = run(O, [("LP", 0, "C"), ("LP", 1, "D")], 1, -1)
        out[f"O{a}_SbF"] = run(O, [("Sb", 0, "C"), ("F", 1, "D")], 1, -1)
        out[f"O{a}_SbSb"] = run(O, [("Sb", 0, "C"), ("Sb", 1, "D")], 2, -1)
        print(a, round(time.time() - t0, 1), {k: len(v) for k, v in out.items()}, flush=True)
    json.dump(out, open(L.OUT / "nonbps_offshell.json", "w"), indent=0)
    print("done", round(time.time() - t0, 1))
