#!/usr/bin/env python3
"""Stage 26: letters with symmetrized covariant derivatives, e^{alpha.D} X, for the Feynman-parameter engine.

Letters (Stage 25 normalization): f = frak f (linear + g[V_{+1},V_{+2}] part), lb<a> = lambdabar_a (a = 0: +dot,
1: -dot), c = ghost.  Evanescent closures: E_f (linear + g[Vhat, Lambda] part); E_lb = E_c = 0 (Stage 25 Lemma).
e^{alpha.D} X with D = d + g[V, .]:
    linear level  e^{i alpha.p_X} X                               (generating factor, kept symbolic by fp.py)
    order g       g int_0^1 ds [alpha.V_+, X_lin] e^{i alpha.(p_X + s p_V)}   (Duhamel; explicit alpha in genE)
The order-g pieces of X itself (f_nl, Ef_nl) carry the plain factor e^{i alpha.p_X}.
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "stage25"))
import bmhv as B
import model as MD
import fp as FP

FP.SIG = MD.SIG
g = MD.g


class LTerm(B.Term):
    """Term with per-slot letter/weight tags and an optional trailing genE axis (size 5)."""

    def __init__(self, slots, tensor, mom_slots=(), hat_mom=(), bilinears=(), colour=(), name="", order=0,
                 letter=None, weight=None, genE=False):
        self.genE = genE
        t = np.array(tensor, dtype=complex)
        if genE:
            # validate the remaining axes with the base class on a slice
            B.Term.__init__(self, slots, t[..., 0], mom_slots, hat_mom, bilinears, colour, name, order)
            self.tensor = t
        else:
            B.Term.__init__(self, slots, t, mom_slots, hat_mom, bilinears, colour, name, order)
        self.letter = letter or [None] * len(slots)
        self.weight = weight or ["1"] * len(slots)


def tag(terms, letter):
    out = []
    for t in terms:
        out.append(LTerm(t.slots, t.tensor, t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.name, t.order,
                         letter=[letter] * len(t.slots)))
    return out


def letter_pieces(kind, col, letter, evanescent=False):
    """pieces of e^{alpha.D} X (or of e^{alpha.D} E_X) with colour label col; letter 'X' or 'Y' selects alpha/beta"""
    if kind == "f":
        base = MD.E_f(col) if evanescent else MD.f_part(col)
    elif kind.startswith("lb"):
        if evanescent:
            return []
        base = MD.spinor_component(2 + int(kind[2]), col)
    elif kind == "c":
        if evanescent:
            return []
        base = MD.ghost_c(col)
    elif kind in ("phib", "Psi"):
        if evanescent:
            return []                 # closed exactly in d dimensions (Stage 26 matter continuation)
        import mmodel as MM
        if kind == "phib":
            base = [B.Term([MM.SSlot("Sb", "x")], np.array(1.0 + 0j), colour=[("d", "x", col)], name="phib")]
        else:
            T = np.zeros(4, dtype=complex)
            T[0] = 1
            base = [B.Term([MM.SSlot("L", "x", sp="P")], T, bilinears=[("c", 0, [])], colour=[("d", "x", col)],
                           name="psi+")]
    else:
        raise ValueError(kind)
    pieces = tag(base, letter)
    lin = [t for t in base if t.order == 0]
    assert len(lin) == 1
    pieces += duhamel(lin[0], col, letter)
    return pieces


def duhamel(t, col, letter):
    """g [alpha.V_+, X_lin]^col = g alpha^a sig^mu_{+a} F_{col, v, k} V^v_mu X^k ;  weights: X slots 1, V slot 's'"""
    gi = (1, 2) if letter == "X" else (3, 4)
    # rename X's colour delta ('d', slotcol, col) -> ('d', slotcol, '_k')
    newcol = []
    for c in t.colour:
        if c[0] == "d":
            a, b = c[1], c[2]
            newcol.append(("d", a, "_k") if b == col else ("d", "_k", b) if a == col else c)
        else:
            raise ValueError("Duhamel piece of a nonlinear term")
    slots = [B.Slot("V", "v")] + list(t.slots)
    nbar = sum(1 for s in t.slots if s.axis())
    nm = len(t.mom_slots)
    T = np.zeros((4,) + t.tensor.shape + (5,), dtype=complex)
    for mu in range(4):
        for a in range(2):
            T[mu, ..., gi[a]] += g * MD.SIG[mu][0, a] * t.tensor
    mom = [s + 1 for s in t.mom_slots]
    hm = [(s + 1, l) for s, l in t.hat_mom]
    bil = [(x if x == "c" else x + 1, y if y == "c" else y + 1, w) for x, y, w in t.bilinears]
    colour = [(col, "v", "_k")] + newcol
    return [LTerm(slots, T, mom, hm, bil, colour, name=f"D[{t.name}]", order=t.order + 1,
                  letter=[letter] * len(slots), weight=["s"] + ["1"] * len(t.slots), genE=True)]


def product(xs, ys, sign=1):
    """operator product of piece lists; slot order xs then ys; at most one genE factor"""
    out = []
    for a in xs:
        for b in ys:
            if a.genE and b.genE:
                continue
            n1 = len(a.slots)
            slots = [reslot(s, "1") for s in a.slots] + [reslot(s, "2") for s in b.slots]
            na_b = sum(1 for s in a.slots if s.axis())
            nb_b = sum(1 for s in b.slots if s.axis())
            na_m, nb_m = len(a.mom_slots), len(b.mom_slots)
            ta, tb = a.tensor, b.tensor
            ga = 1 if a.genE else 0
            gb = 1 if b.genE else 0
            T = np.multiply.outer(ta, tb)
            # axes of T: [a bar, a mom, (a genE), b bar, b mom, (b genE)]
            A0 = 0
            ab = list(range(A0, A0 + na_b)); am = list(range(A0 + na_b, A0 + na_b + na_m))
            ag = [A0 + na_b + na_m] if ga else []
            B0 = na_b + na_m + ga
            bb = list(range(B0, B0 + nb_b)); bm = list(range(B0 + nb_b, B0 + nb_b + nb_m))
            bg = [B0 + nb_b + nb_m] if gb else []
            perm = ab + bb + am + bm + ag + bg
            T = np.transpose(T, perm) * sign
            mom = list(a.mom_slots) + [n1 + j for j in b.mom_slots]
            hm = [(si, "1" + l) for si, l in a.hat_mom] + [(n1 + si, "2" + l) for si, l in b.hat_mom]
            bil = [(x, y, ["1" + w for w in ws]) for x, y, ws in a.bilinears] + \
                  [(x if x == "c" else n1 + x, y if y == "c" else n1 + y, ["2" + w for w in ws]) for x, y, ws in b.bilinears]

            def rc(c, pre, cols):
                if c[0] == "d":
                    return ("d",) + tuple(pre + x if x in cols else x for x in c[1:])
                return tuple(pre + x if x in cols else x for x in c)
            ca = {s.col for s in a.slots}
            cb = {s.col for s in b.slots}
            # vertex-local dummies '_k' of the two factors must stay distinct
            def rd(c, pre):
                return tuple(("_" + pre + x[1:]) if (isinstance(x, str) and x.startswith("_")) else x for x in c)
            col = [rd(rc(c, "1", ca), "1") for c in a.colour] + [rd(rc(c, "2", cb), "2") for c in b.colour]
            out.append(LTerm(slots, T, mom, hm, bil, col, name=f"{a.name}*{b.name}", order=a.order + b.order,
                             letter=a.letter + b.letter, weight=a.weight + b.weight, genE=bool(ga or gb)))
    return out


PARITY = {"f": 0, "lb0": 1, "lb1": 1, "c": 1, "phib": 0, "Psi": 1}


def reslot(s, pre):
    lab = None if s.label is None else pre + s.label
    if hasattr(s, "sp"):
        return s.__class__(s.f, pre + s.col, s.hat, lab, sp=s.sp)
    return B.Slot(s.f, pre + s.col, s.hat, lab)


def family(X, Y):
    """E and O insertions for tr(e^{alpha.D} X  e^{beta.D} Y), colours A (X) and B (Y)"""
    Ox = letter_pieces(X, "A", "X")
    Oy = letter_pieces(Y, "B", "Y")
    Ex = letter_pieces(X, "A", "X", evanescent=True)
    Ey = letter_pieces(Y, "B", "Y", evanescent=True)
    E = product(Ex, Oy) + product(Ox, Ey, sign=(-1) ** PARITY[X])
    O = product(Ox, Oy)
    odd = (PARITY[X] + PARITY[Y]) % 2 == 1
    return dict(E=B.Vertex("E", E, 0), O=B.Vertex("O", O, 0), odd=odd)
