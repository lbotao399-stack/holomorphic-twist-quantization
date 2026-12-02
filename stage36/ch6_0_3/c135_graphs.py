#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- one-loop cut triangles of the one-loop master formula eq:s1-master-workflow, graph by
graph, for a two-letter operator O = X(x) Y(x) with X on line 1 (adjacent to V1) and Y on line 3 (adjacent to V2):

  s_1 O  >=  - Wick_{P,P}( {V1, O}_{Kcheck} V2 )        cut on line 1 (operator cut at X)
             - Wick_{P,P}( {V1, V2}_{Kcheck} O )         cut on line 2 (bulk cut, from -(1/hbar) 1/2 {S,S}_Kcheck O)
             - Wick_{P,P}( {V2, O}_{Kcheck} V1 )         cut on line 3 (operator cut at Y)

(the -1 of the operator cuts is the -S/hbar of e^{-S/hbar}; the -1 of the bulk cut is -(1/hbar) E_bulk), with the
antibracket {A,B} = (d_r A/d phi^dd)(d_l B/d phi) - (d_r A/d phi)(d_l B/d phi^dd) and the Wick contraction
<u v> = P(u,v)(l_v) for u to the left of v (P from c135_action.prop_numerator).  Grassmann signs are computed on
the explicit ordered monomials.  Colour is symbolic: every vertex carries one tensor (C_ABC, (t_A)^J_I, W_IJK,
Wbar^IJK) whose slots are labelled x (letter X), y (letter Y), k (line 2), o1, o2 (outputs at V1, V2).

Momenta: q = k1 (vars 0..3), k2 = q + p1, k3 = q + p1 + p2; output letters carry incoming p1 (V1), p2 (V2).
Results are in units of 1/(16 pi^2); the couplings g, W, Wbar are stripped (their powers are read off the tensors).
"""
import sys, itertools
from pathlib import Path
from fractions import Fraction as Fr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_core import *            # noqa
from c135_action import *          # noqa
import c135_integrals as INT

QVEC = [Poly.var(i) for i in range(4)]
P1VEC = [Poly.var(4 + i) for i in range(4)]
P2VEC = [Poly.var(8 + i) for i in range(4)]


def vadd(*vs):
    out = [Poly() for _ in range(4)]
    for v in vs:
        out = [a + b for a, b in zip(out, v)]
    return out


def vneg(v):
    return [a.scale(-1) for a in v]


K1 = QVEC
K2 = vadd(QVEC, P1VEC)
K3 = vadd(QVEC, P1VEC, P2VEC)
LINEMOM = {"k1": K1, "k2": K2, "k3": K3, "-k1": vneg(K1), "-k2": vneg(K2), "-k3": vneg(K3)}


def subst_k(P, kvec):
    """substitute variables 0..3 of P (a polynomial in k) by the 4 polys kvec"""
    out = Poly()
    pw = {}
    for e, c in P.items():
        term = Poly()
        term[(0,) * 4 + e[4:]] = c
        for mu in range(4):
            n = e[mu]
            if n:
                key = (mu, n)
                if key not in pw:
                    acc = Poly.const(1)
                    for _ in range(n):
                        acc = acc * kvec[mu]
                    pw[key] = acc
                term = term * pw[key]
        out = out + term
    return out


SPECIES = {}
for L in LETTERS:
    s = L
    if L[0] == "V":
        s = "Vd" if L.endswith("d") else "V"
    elif L.startswith("lb"):
        s = "lbd" if L.endswith("d") else "lb"
    elif L.startswith("psib"):
        s = "psibd" if L.endswith("d") else "psib"
    SPECIES[L] = s


# ----------------------------------------------------------------------------------------------------------------
# colour bookkeeping
# ----------------------------------------------------------------------------------------------------------------
def perm_sign(seq):
    seq = list(seq)
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def canon_tensor(name, labels):
    if name == "C":
        if len(set(labels)) < 3:
            return None, 0
        srt = tuple(sorted(labels))
        return ("C",) + srt, perm_sign(labels)
    if name in ("W", "Wb"):
        return (name,) + tuple(sorted(labels)), 1
    return (name,) + tuple(labels), 1


def colour_key(t1, l1, t2, l2):
    a, s1 = canon_tensor(t1, l1)
    b, s2 = canon_tensor(t2, l2)
    if a is None or b is None:
        return None, 0
    return tuple(sorted([a, b])), s1 * s2


# ----------------------------------------------------------------------------------------------------------------
# Grassmann monomial operations on sequences of (letter, legid)
# ----------------------------------------------------------------------------------------------------------------
def _par(seq, i0, i1):
    return sum(par(seq[i][0]) for i in range(i0, i1))


def right_remove(seq, i):
    s = -1 if (par(seq[i][0]) * _par(seq, i + 1, len(seq))) % 2 else 1
    return s, seq[:i] + seq[i + 1:]


def left_remove(seq, i):
    s = -1 if (par(seq[i][0]) * _par(seq, 0, i)) % 2 else 1
    return s, seq[:i] + seq[i + 1:]


def contract(seq, legA, legB):
    """Wick contraction of the two letters with leg ids legA, legB; returns sign, (left letter, right letter,
    right legid), remaining seq"""
    ia = next(i for i, x in enumerate(seq) if x[1] == legA)
    ib = next(i for i, x in enumerate(seq) if x[1] == legB)
    i, j = min(ia, ib), max(ia, ib)
    s = -1 if (par(seq[j][0]) * _par(seq, i + 1, j)) % 2 else 1
    left, right = seq[i], seq[j]
    rest = seq[:i] + seq[i + 1:j] + seq[j + 1:]
    return s, left, right, rest


# ----------------------------------------------------------------------------------------------------------------
# engine
# ----------------------------------------------------------------------------------------------------------------
class TriangleEngine:
    def __init__(self, gauge_op, terms=None, tag=""):
        self.G = gauge_op
        self.tag = tag
        self.terms = terms if terms is not None else cubic_terms()
        self._pcache = {}
        self._nz = {}
        K = [Poly.var(i) for i in range(4)]
        # nonzero propagator table P(u,v)(k), k symbolic (vars 0..3)
        mK = [x.scale(-1) for x in K]
        self.P = {}
        for u in LETTERS:
            img = self.G(u, mK)
            for cv in img:
                v = conj(cv)
                N = prop_numerator(self.G, u, v, K)
                if not N.iszero():
                    self.P[(u, v)] = N
        for (u, v) in self.P:
            self._nz.setdefault(u, set()).add(v)
        # vertex role entries
        self.V1 = {}       # letter at A-leg -> list of (term index, iA, iB, iE)
        self.V2 = {}       # (letter at A-leg, letter at B-leg) -> list of (term index, jA, jB, jE)
        for ti, T in enumerate(self.terms):
            n = len(T.letters)
            for iA, iB in itertools.permutations(range(n), 2):
                iE = 3 - iA - iB
                self.V1.setdefault(T.letters[iA], []).append((ti, iA, iB, iE))
                self.V2.setdefault((T.letters[iA], T.letters[iB]), []).append((ti, iA, iB, iE))
        self._mf = {}

    # --- kernels ---
    def prop(self, u, v, momkey):
        """<u v> with v carrying incoming momentum LINEMOM[momkey]"""
        key = (u, v, momkey)
        if key not in self._pcache:
            N = self.P.get((u, v))
            self._pcache[key] = None if N is None else subst_k(N, LINEMOM[momkey])
        return self._pcache[key]

    def linked(self, u, v, cut):
        if cut:
            return conj(u) == v
        return v in self._nz.get(u, ())

    def vertex_factor(self, which, ti, iA, iB, iE):
        """momentum factor of term ti with legs assigned (V1: A=+k1, B=-k2, E=p1; V2: A=+k2, B=-k3, E=p2)"""
        key = (which, ti, iA, iB, iE)
        if key not in self._mf:
            T = self.terms[ti]
            lm = [None] * 3
            if which == 1:
                lm[iA], lm[iB], lm[iE] = K1, vneg(K2), P1VEC
            else:
                lm[iA], lm[iB], lm[iE] = K2, vneg(K3), P2VEC
            self._mf[key] = T.momentum_factor(lm)
        return self._mf[key]

    # --- one graph ---
    def graph(self, m, Xc, Yc, e1, e2):
        """Xc = (letter, coefPoly at momentum -k1), Yc = (letter, coefPoly at momentum +k3);
        e1 = (ti, iA, iB, iE) for V1, e2 = (tj, jA, jB, jE) for V2.  Returns (numerator Poly, colour key, out1, out2,
        label) or None."""
        x, cx = Xc
        y, cy = Yc
        T1, T2 = self.terms[e1[0]], self.terms[e2[0]]
        _, iA, iB, iE = e1
        _, jA, jB, jE = e2
        V1seq = [(T1.letters[i], ("v1", i)) for i in range(3)]
        V2seq = [(T2.letters[i], ("v2", i)) for i in range(3)]
        Oseq = [(x, ("o", 0)), (y, ("o", 1))]
        sign = -1
        kern = Poly.const(1)
        if m == 1:
            s1, A = right_remove(V1seq, iA)
            s2, B = left_remove(Oseq, 0)
            w = omega(T1.letters[iA], x)
            if w.iszero():
                return None
            seq = A + B + V2seq
            sign *= s1 * s2
            kern = kern.scale(w)
            pairs = [(("v1", iB), ("v2", jA)), (("o", 1), ("v2", jB))]
        elif m == 3:
            s1, A = right_remove(V2seq, jB)
            s2, B = left_remove(Oseq, 1)
            w = omega(T2.letters[jB], y)
            if w.iszero():
                return None
            seq = A + B + V1seq
            sign *= s1 * s2
            kern = kern.scale(w)
            pairs = [(("o", 0), ("v1", iA)), (("v1", iB), ("v2", jA))]
        else:
            s1, A = right_remove(V1seq, iB)
            s2, B = left_remove(V2seq, jA)
            w = omega(T1.letters[iB], T2.letters[jA])
            if w.iszero():
                return None
            seq = A + B + Oseq
            sign *= s1 * s2
            kern = kern.scale(w)
            pairs = [(("v1", iA), ("o", 0)), (("v2", jB), ("o", 1))]
        # momentum of each leg (incoming)
        legmom = {("o", 0): "-k1", ("o", 1): "k3", ("v1", iA): "k1", ("v1", iB): "-k2",
                  ("v2", jA): "k2", ("v2", jB): "-k3"}
        for la, lb in pairs:
            s, left, right, seq = contract(seq, la, lb)
            sign *= s
            P = self.prop(left[0], right[0], legmom[right[1]])
            if P is None:
                return None
            kern = kern * P
        assert len(seq) == 2
        if seq[0][1][0] == "v2":           # order outputs as (V1 output, V2 output)
            if par(seq[0][0]) * par(seq[1][0]) % 2:
                sign = -sign
            seq = [seq[1], seq[0]]
        out1, out2 = seq[0][0], seq[1][0]
        # vertex_factor already contains the term coefficients T.coef
        num = (kern * cx * cy * self.vertex_factor(1, *e1) * self.vertex_factor(2, *e2)).scale(sign)
        # colour
        lab1 = [None] * 3
        lab1[iA], lab1[iB], lab1[iE] = "x", "k", "o1"
        lab2 = [None] * 3
        lab2[jA], lab2[jB], lab2[jE] = "k", "y", "o2"
        t1, sl1 = T1.colour
        t2, sl2 = T2.colour
        ck, cs = colour_key(t1, [lab1[i] for i in sl1], t2, [lab2[i] for i in sl2])
        if ck is None:
            return None
        num = num.scale(cs)
        label = (m, SPECIES[x], SPECIES[T1.letters[iA]], SPECIES[T1.letters[iB]], SPECIES[T2.letters[jA]],
                 SPECIES[T2.letters[jB]], SPECIES[y], T1.name, T2.name)
        return num, ck, out1, out2, label

    def pair(self, Xname, Yname, keep_labels=True, extra_X=None, extra_Y=None):
        """all cut triangles for O = X Y; returns dict label -> dict (colour, out1, out2) -> numerator Poly"""
        Xlc, _ = bps_letter(Xname, vneg(K1)) if extra_X is None else extra_X(vneg(K1))
        Ylc, _ = bps_letter(Yname, K3) if extra_Y is None else extra_Y(K3)
        res = {}
        count = 0
        for m in (1, 2, 3):
            for x, cx in Xlc.items():
                for a1, lst1 in self.V1.items():
                    if not self.linked(x, a1, m == 1) and not self.linked(a1, x, m == 1):
                        continue
                    for e1 in lst1:
                        b1 = self.terms[e1[0]].letters[e1[2]]
                        for y, cy in Ylc.items():
                            for (a2, b2), lst2 in self.V2.items():
                                if not (self.linked(b1, a2, m == 2) or self.linked(a2, b1, m == 2)):
                                    continue
                                if not (self.linked(b2, y, m == 3) or self.linked(y, b2, m == 3)):
                                    continue
                                for e2 in lst2:
                                    g = self.graph(m, (x, cx), (y, cy), e1, e2)
                                    if g is None:
                                        continue
                                    num, ck, o1, o2, label = g
                                    if num.iszero():
                                        continue
                                    count += 1
                                    lab = label if keep_labels else (m,)
                                    d = res.setdefault(lab, {})
                                    kk = (ck, o1, o2)
                                    d[kk] = d[kk] + num if kk in d else num
        self.last_count = count
        return res


# ----------------------------------------------------------------------------------------------------------------
# integration of numerators
# ----------------------------------------------------------------------------------------------------------------
PVARS = list(range(4, 12))


def integrate(num, m, kind="fin"):
    """num: Poly in (q, p1, p2, s); returns (rat, log2, log3) Polys in (p1, p2, s) for the finite part
    (kind='fin'), the 1/eps coefficient ('div1') or the 1/eps^2 coefficient ('div2'), in units of 1/(16 pi^2)."""
    byq = {}
    for e, c in num.items():
        a = e[:4]
        rest = (0, 0, 0, 0) + e[4:]
        byq.setdefault(a, Poly())[rest] = c
    out = [Poly(), Poly(), Poly()]
    tk = f"fin{m}" if kind == "fin" else f"{kind}_{m}"
    for a, cpol in byq.items():
        tab = INT.table_entry(a, tk)
        if not tab:
            continue
        for pe, (r, l2, l3) in tab.items():
            mono = Poly()
            mono[(0, 0, 0, 0) + tuple(pe) + (0,)] = ONE
            prod = cpol * mono
            for idx, val in enumerate((r, l2, l3)):
                if val != 0:
                    out[idx] = out[idx] + prod.scale(Q2(val))
    return out


def integrate_log_uncut(num):
    byq = {}
    for e, c in num.items():
        byq.setdefault(e[:4], Poly())[(0, 0, 0, 0) + e[4:]] = c
    out = Poly()
    for a, cpol in byq.items():
        tab = INT.table_entry(a, "log")
        for pe, (r, _, _) in tab.items():
            mono = Poly()
            mono[(0, 0, 0, 0) + tuple(pe) + (0,)] = ONE
            out = out + (cpol * mono).scale(Q2(r))
    return out
