#!/usr/bin/env python3
"""Stage 26 (chiral): s_1 of tr(e^{th1.D}X e^{th2.D}Y) for chiral multiplets in arbitrary representations, BMHV.
Letters: f, lb0, lb1, c (adjoint) and phib:<m>, Psi:<m> (species m).  Parts (fixed xi, summed in the class):
  E [E_O], DS [Delta_SUSY (x) O] (quadratic and cubic), DB [Delta_BRST (x) O], each also with one Feynman mixing A_1.
Usage: python3 crun.py MODEL X Y channel ...      e.g.  python3 crun.py su5_10_5b f phib:P1 SbP1.L
Output: stage26/chiral/out/<MODEL>_<X>_<Y>_<channel>.pkl
"""
import itertools, pickle, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import bmhv as B
import dmodel as DM
import fp as FP
import mmodel as MM
import cmodel as CM
import cring as CR
import model as MD

OUT = HERE / "out"
OUT.mkdir(exist_ok=True)


def letter_pieces(kind, col, letter, evanescent=False):
    if ":" not in kind:
        return DM.letter_pieces(kind, col, letter, evanescent)
    k, m = kind.split(":")
    if evanescent:
        return []
    gi = (1, 2) if letter == "X" else (3, 4)
    if k == "phib":
        base = B.Term([MM.SSlot("Sb", "x", sp=m)], np.array(1.0 + 0j), colour=[("d", "x", col)], name="phib")
        # nabla phibar = d phibar - g phibar V rho :  [th.V, phibar]_col = - th V^v phibar_k rho(v)_{k col}
        T = np.zeros((4, 5), dtype=complex)
        for mu in range(4):
            for a in range(2):
                T[mu, gi[a]] = -MM.g * MM.SIG[mu][0, a]
        duh = DM.LTerm([MM.SSlot("V", "v"), MM.SSlot("Sb", "x", sp=m)], T, colour=[("r", m, "v", "_k", col), ("d", "x", "_k")],
                       name="D[phib]", order=1, letter=[letter] * 2, weight=["s", "1"], genE=True)
    else:
        e0 = np.zeros(4, dtype=complex); e0[0] = 1
        base = B.Term([MM.SSlot("L", "x", sp=m)], e0, bilinears=[("c", 0, [])], colour=[("d", "x", col)], name="psi+")
        # nabla psi = d psi + g V rho psi :  [th.V, psi]^col = th V^v rho(v)_{col k} psi^k
        T = np.zeros((4, 4, 5), dtype=complex)
        for mu in range(4):
            for a in range(2):
                T[mu, :, gi[a]] = MM.g * MM.SIG[mu][0, a] * e0
        duh = DM.LTerm([MM.SSlot("V", "v"), MM.SSlot("L", "x", sp=m)], T, bilinears=[("c", 1, [])],
                       colour=[("r", m, "v", col, "_k"), ("d", "x", "_k")], name="D[psi+]", order=1,
                       letter=[letter] * 2, weight=["s", "1"], genE=True)
    return DM.tag([base], letter) + [duh]


def parity(kind):
    if ":" in kind:
        return 1 if kind.startswith("Psi") else 0
    return DM.PARITY[kind]


def family(X, Y):
    Ox, Oy = letter_pieces(X, "A", "X"), letter_pieces(Y, "B", "Y")
    Ex, Ey = letter_pieces(X, "A", "X", True), letter_pieces(Y, "B", "Y", True)
    E = DM.product(Ex, Oy) + DM.product(Ox, Ey, sign=(-1) ** parity(X))
    O = DM.product(Ox, Oy)
    return dict(E=B.Vertex("E", E, 0), O=B.Vertex("O", O, 0), odd=(parity(X) + parity(Y)) % 2 == 1)


def sequences(V, insert=None, mix=False, order=2):
    """vertex sequences of total order <= order from the cubic/quartic set V, optionally with one insertion vertex
    and one Feynman mixing"""
    out = []
    for L in range(0, 3):
        for s in itertools.product(V["verts"], repeat=L):
            base = [list(s)]
            if mix:
                base = [b[:p] + [V["MIX"]] + b[p:] for b in base for p in range(len(b) + 1)]
            for b in base:
                if insert is None:
                    if sum(v.order for v in b) <= order:
                        out.append(b)
                    continue
                for D in insert:
                    for p in range(len(b) + 1):
                        q = b[:p] + [D] + b[p:]
                        if sum(v.order for v in q) <= order:
                            out.append(q)
    return out


def parse_channel(code):
    a, b = code.split(".")
    return [(a, 0, "C"), (b, 1, "D")]


def run(model_name, X, Y, channels, parts=("E", "DS", "DB", "DB_mix")):
    import rep as RP
    mdl = RP.model(model_name)
    species = list(mdl["reps"].keys())
    V = CM.build(species)
    fam = family(X, Y)
    for code in channels:
        ext = parse_channel(code)
        t0 = time.time()
        eng = FP.FPEngine(n_ext=2, nx=5)
        ring = CR.CRing(MD.Model, eng, ldeg=2)
        total = {}
        spec = {"E": (fam["E"], None, False), "E_mix": (fam["E"], None, True),
                "DS": (fam["O"], [V["DS2"], V["DS3"]], False), "DS_mix": (fam["O"], [V["DS2"], V["DS3"]], True),
                "DB": (fam["O"], [V["DB"]], False), "DB_mix": (fam["O"], [V["DB"]], True)}
        for part in parts:
            Xv, ins, mix = spec[part]
            acc = {}
            if not Xv.terms:
                total[part] = acc
                continue
            for seq in sequences(V, ins, mix):
                res = ring.run(Xv, seq, ext, order=2)
                for key, d in res.items():
                    for ee, dd in d.items():
                        for npow, arr in dd.items():
                            slot = acc.setdefault(key, {}).setdefault(ee, {})
                            slot[npow] = slot.get(npow, 0) + arr
            if part.startswith("D") and fam["odd"]:
                acc = {k: {ee: {p: -v for p, v in dd.items()} for ee, dd in d.items()} for k, d in acc.items()}
            clean = {}
            for k, d in acc.items():
                for ee, dd in d.items():
                    for p, v in dd.items():
                        if np.abs(v).max() > 1e-12:
                            clean.setdefault(k, {}).setdefault(ee, {})[p] = v
            total[part] = clean
        fn = OUT / f"{model_name}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}.pkl"
        pickle.dump(dict(model=model_name, X=X, Y=Y, channel=code, externals=ext, results=total,
                         mons=ring.mons), open(fn, "wb"))
        print(model_name, X, Y, code, "%.1fs" % (time.time() - t0), {p: len(v) for p, v in total.items()}, flush=True)


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
