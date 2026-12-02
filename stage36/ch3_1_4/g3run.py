#!/usr/bin/env python3
"""Stage 36 / Ch3-4: order-g^2 (off-shell) and order-g^3 BMHV graphs of the coincident operators
    O_1 = phibar_A(x) fhat_B(x)       (open colour: A in R*, B adjoint)
    O_2 = phibar_A(x) psihat_+^B(x)    (open colour: A in R*, B in R)
in the author's single-Majorana scheme (variant A) or with the antisymmetric hat-gluon coupling (variant H), with the
Taylor-mode engine (stage25/bmhv.py; general external momenta, UV part by Taylor expansion), symbolic colour.

Graphs: all one-loop rings  [E_O] (x) S_d^k  and  [Delta (x) O] (x) S_d^k  with
    S_d   : cubic vertices (gaugino-gluon, 3-gluon, ghost, chiral Psi-gluon, scalar-gluon, D-term, Yukawas, W, Wbar),
            quartic vertices (scalar seagull bar+hat, 4-gluon bar/hat parts, stage35/ch03_explicit/mext.py);
    Delta : Delta_SUSY cubic (DS[g], DS[Wb], DS[W]) and quartic (DS4: s_lin of the quartic action + s_nl of the cubic
            action, all terms kept), Delta_BRST = -g B_S - g/2 B_A (variant A; exactly cubic) or -g B_S (variant H).
Channels: O_1, g^2: (phibar, lambdabar) emax 1;  g^3: (phibar, lambdabar, V) at zero momentum.
          O_2, g^2: (lambdabar, lambdabar) emax 1; g^3: (lambdabar, lambdabar, V) at zero momentum.
Output: out/g3_<variant>_<op>_<order>.pkl  {sequence label: {engine colour key: sympy expr (BPS sector, finite part)}}
Usage: python3 g3run.py VARIANT OP ORDER [CHAN MIX]   (OP in O1, O2; ORDER in 2, 3; CHAN L or c (O1 second output); MIX 0/1: one O(xi) gauge-fixing mixing vertex)
"""
import itertools, pickle, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
import majmodel as MJ
import mmodel as MM
import cmodel as CM
import cring as CR
import crun as CRN
import dmodel as DM
import model as MD
import bmhv as B
import analyze as AN
sys.path.insert(0, str(MJ.ROOT / "stage35" / "ch03_explicit"))
import mext  # noqa: E402  (four-gluon vertex)

g = MJ.g


def delta_quartic(V, R_susy):
    """quartic part of s_d S_d (O(xi)): s_lin on quartic action terms + s_nl on cubic action terms"""
    quartic = [t for v in V["verts"] if v.order == 2 for t in v.terms]
    out = []
    for T in quartic:
        for j, s in enumerate(T.slots):
            for R in R_susy(s):
                if R.order == 0:
                    out += MM.substitute(T, j, R, "left")
    for T in V["cubic"]:
        for j, s in enumerate(T.slots):
            for R in R_susy(s):
                if R.order == 1:
                    out += MM.substitute(T, j, R, "left")
    out = [t for t in out if len(t.slots) == 4 and np.abs(t.tensor).max() > 1e-14]
    return [B.Term(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, 0) for t in out]


def letters(op):
    base = lambda kind, col, let, ev=False: [t for t in CRN.letter_pieces(kind, col, let, ev) if not t.name.startswith("D[")]
    if op == "O1":
        X, Y = "phib:P", "f"
    else:
        X, Y = "phib:P", "Psi:P"
    Ox, Oy = base(X, "A", "X"), base(Y, "B", "Y")
    Ex, Ey = base(X, "A", "X", True), base(Y, "B", "Y", True)
    E = DM.product(Ex, Oy) + DM.product(Ox, Ey, sign=(-1) ** CRN.parity(X))
    O = DM.product(Ox, Oy)
    odd = (CRN.parity(X) + CRN.parity(Y)) % 2 == 1
    return B.Vertex("E", E, 0), B.Vertex("O", O, 0), odd


def sequences(verts, inserts, order, mix=None):
    out = []
    for L in range(0, 4):
        for s0 in itertools.product(verts, repeat=L):
            bases = [list(s0)] if mix is None else [list(s0[:p]) + [mix] + list(s0[p:]) for p in range(L + 1)]
            for s in bases:
                out += _ins(s, inserts, order)
    return out


def _ins(s, inserts, order):
    if inserts is None:
        return [s] if sum(v.order for v in s) <= order else []
    out = []
    for D in inserts:
        for p in range(len(s) + 1):
            q = s[:p] + [D] + s[p:]
            if sum(v.order for v in q) <= order:
                out.append(q)
    return out


def main(variant, op, order, chan="L", mixflag=0):
    hg = variant == "H"
    V = MJ.build(hat_gluon=hg, with_w=True, keep_ds=(3,))
    G4 = mext.four_gluon()
    V["verts"].append(B.Vertex("4g", [MM.retag(t) for t in G4.terms], 2))
    DS, DB = MJ.insertion_vertices(V, hat_gluon=hg)
    inserts = list(DS) + list(DB)
    if order == 3:
        D4 = delta_quartic(V, V["R_susy"])
        if D4:
            inserts.append(B.Vertex("DS4", D4, 2))
        print("quartic Delta_SUSY terms:", len(D4), flush=True)
    E, O, odd = letters(op)
    if op == "O1":
        ext = [("SbP", 0, "C"), (chan, 1, "D")] + ([("V", 2, "E")] if order == 3 else [])
    else:
        ext = [("L", 0, "C"), ("L", 1, "D")] + ([("V", 2, "E")] if order == 3 else [])
    emax = (1 if order == 2 else 0) + (1 if chan == "c" else 0)
    eng = B.Engine(n_ext=len(ext), emax=emax)
    ring = CR.CRingT(MD.Model, eng)
    store = {}
    t0 = time.time()
    mix = V["MIX"] if mixflag else None
    jobs = [("E", E, s) for s in sequences(V["verts"], None, order, mix)] + \
           [("D", O, s) for s in sequences(V["verts"], inserts, order, mix)]
    print(len(jobs), "sequences", flush=True)
    for i, (kind, X, s) in enumerate(jobs):
        if not X.terms:
            continue
        res = ring.run(X, s, ext, order=order)
        lab = kind + ":" + ">".join(v.name for v in s)
        for ck, d in res.items():
            expr = 0
            for ee, dd in d.items():
                if 1 not in dd:
                    continue
                a = np.asarray(dd[1])
                if np.abs(a).max() < 1e-13:
                    continue
                expr += bps3((-2 * a).reshape(-1), a.shape, ext, ee)
            expr = AN.sp.expand(expr)
            if kind == "D" and odd:
                expr = -expr
            if expr != 0:
                store.setdefault(lab, {})[ck] = store.get(lab, {}).get(ck, 0) + expr
        if i % 50 == 0:
            print(i, lab, "%.0fs" % (time.time() - t0), flush=True)
        del res
    suf = "" if (chan == "L" and not mixflag) else f"_{chan}{'_mix' if mixflag else ''}"
    fn = HERE / "out" / f"g3_{variant}_{op}_{order}{suf}.pkl"
    pickle.dump(dict(variant=variant, op=op, order=order, externals=ext, store=store), open(fn, "wb"))
    print("done", fn.name, len(store), "labels", "%.0fs" % (time.time() - t0), flush=True)


EP = AN.sp.symbols("e1 e2")


def bps3(arr, shape, ext, mono):
    """analyze.bps_poly for up to three legs (third-leg holomorphic momentum e1, e2)"""
    sp = AN.sp
    arr = np.array(arr).reshape(shape)
    h = [AN.bp, AN.cp, EP]
    mom = 1
    for j in range(len(ext)):
        for mu in range(4):
            k = mono[4 * j + mu]
            if k:
                mom *= sp.expand(sum(AN.nsimp(AN.MH[mu, a]) * h[j][a] for a in range(2))) ** k
    legs_axes = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = AN.lb0 if j == 0 else AN.lb1
            legs_axes.append({2: lb[0], 3: lb[1]})
        elif f == "V":
            Vp = AN.V0 if j == 0 else (AN.V1 if j == 1 else sp.symbols("VE1 VE2"))
            legs_axes.append({mu: sum(AN.nsimp(AN.MH[mu, a]) * Vp[a] for a in range(2)) for mu in range(4)})
        else:
            legs_axes.append(None)
    axes_legs = [la for la in legs_axes if la is not None]
    tot = 0
    for idx in itertools.product(*[list(la.keys()) for la in axes_legs]):
        v = arr[idx] if axes_legs else arr
        if abs(v) < 1e-12:
            continue
        term = AN.nsimp(complex(v))
        for la, i in zip(axes_legs, idx):
            term *= la[i]
        tot += term
    return sp.expand(tot * mom)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], int(a[2]), a[3] if len(a) > 3 else "L", int(a[4]) if len(a) > 4 else 0)
