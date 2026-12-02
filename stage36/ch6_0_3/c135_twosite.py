#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- two-site outputs Theta = sum F(p1,p2) Z1(p1) Z2(p2) (ordered: Z1 emitted at V1, Z2 at V2),
the two-site operators Q = Q_BV + dsusy, iota pi (x) iota pi, h^(2)_{ac,0} (eq:two-leg-homotopy-def), symbolic and
numeric colour, symmetrisation (equality of local operators at coincident points), the predictions 1/4 K_hol of
eq:all-16-general (units 1/(16 pi^2)), and a bispinor pretty-printer.

A two-site object is a dict (colour key, Z1, Z2) -> [rat, log2, log3] (Polys in p1 = vars 4..7, p2 = 8..11, s = 12).
"""
import sys, itertools
from pathlib import Path
from fractions import Fraction as Fr
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_core import *            # noqa
from c135_action import *          # noqa
from c135_graphs import canon_tensor, colour_key, P1VEC, P2VEC, PVARS

PV = {1: P1VEC, 2: P2VEC}


def ts_add(A, B, c=1):
    out = {k: [x.copy() for x in v] for k, v in A.items()}
    for k, v in B.items():
        w = [x.scale(c) for x in v]
        if k in out:
            out[k] = [a + b for a, b in zip(out[k], w)]
        else:
            out[k] = w
        if all(x.iszero() for x in out[k]):
            del out[k]
    return out


def ts_clean(A):
    return {k: v for k, v in A.items() if not all(x.iszero() for x in v)}


def ts_iszero(A):
    return not ts_clean(A)


def ts_from_raw(raw):
    """raw: dict (ck, o1, o2) -> triple"""
    return ts_clean(raw)


def ts_apply(A, op, site, odd):
    """apply a letter operator op (op(letter, k) -> LC) on Z_site with momentum p_site; Koszul sign for odd op on
    site 2: (-1)^{|Z1|}"""
    out = {}
    for (ck, z1, z2), trip in A.items():
        z = z1 if site == 1 else z2
        img = op(z, PV[site])
        sgn = -1 if (odd and site == 2 and par(z1) == 1) else 1
        for nz, cpol in img.items():
            key = (ck, nz, z2) if site == 1 else (ck, z1, nz)
            add = [(x * cpol).scale(sgn) for x in trip]
            out = ts_add(out, {key: add})
    return out


QOP = op_sum(QBV_printed(), dsusy_printed())
IP = iota_pi()
P0 = Pac0_op()


def Q2site(A):
    return ts_add(ts_apply(A, QOP, 1, True), ts_apply(A, QOP, 2, True))


def IPIP(A):
    return ts_apply(ts_apply(A, IP, 1, False), IP, 2, False)


def h2(A):
    """1/2 (P0 x 1 + 1 x P0 + iota pi x P0 + P0 x iota pi)"""
    t1 = ts_apply(A, P0, 1, True)
    t2 = ts_apply(A, P0, 2, True)
    t3 = ts_apply(ts_apply(A, IP, 1, False), P0, 2, True)
    t4 = ts_apply(ts_apply(A, P0, 1, True), IP, 2, False)
    tot = ts_add(ts_add(t1, t2), ts_add(t3, t4))
    return {k: [x.scale(Fr(1, 2)) for x in v] for k, v in tot.items()}


# ----------------------------------------------------------------------------------------------------------------
# symmetrisation (coincident points): F ~ F' iff F + swap F = F' + swap F'
# ----------------------------------------------------------------------------------------------------------------
def swap_poly(P):
    out = Poly()
    for e, c in P.items():
        out[e[:4] + e[8:12] + e[4:8] + e[12:]] = c
    return out


def swap_key(ck):
    ren = {"o1": "o2", "o2": "o1"}
    sgn = 1
    facs = []
    for f in ck:
        nf, s = canon_tensor(f[0], [ren.get(l, l) for l in f[1:]])
        sgn *= s
        facs.append(nf)
    return tuple(sorted(facs)), sgn


def symmetrize(A):
    out = {k: [x.copy() for x in v] for k, v in A.items()}
    for (ck, z1, z2), trip in A.items():
        nk, s = swap_key(ck)
        if par(z1) * par(z2) % 2:
            s = -s
        out = ts_add(out, {(nk, z2, z1): [swap_poly(x).scale(s) for x in trip]})
    return ts_clean(out)


# ----------------------------------------------------------------------------------------------------------------
# numeric colour: su(N) data, matter representation R with a cubic invariant W
# ----------------------------------------------------------------------------------------------------------------
class ColourData:
    def __init__(self, name="su2_2+2+1"):
        self.name = name
        h = Fr(1, 2)
        if name == "su2_2+2+1":
            # t_A = block diag(sigma_A/2, sigma_A/2, 0); C_ABC = eps_ABC; W = eps_ab phi1^a phi2^b S
            sig = [[[ZERO, ONE], [ONE, ZERO]], [[ZERO, -I_], [I_, ZERO]], [[ONE, ZERO], [ZERO, -ONE]]]
            self.nA, self.nR = 3, 5
            self.t = [[[ZERO] * 5 for _ in range(5)] for _ in range(3)]
            for A in range(3):
                for blk in (0, 2):
                    for i in range(2):
                        for j in range(2):
                            self.t[A][blk + i][blk + j] = sig[A][i][j] * h
            self.C = {}
            for p in itertools.permutations(range(3)):
                self.C[p] = Q2(1 if list(p) in ([0, 1, 2], [1, 2, 0], [2, 0, 1]) else -1)
            self.W = {}
            for a in range(2):
                for b in range(2):
                    e = EPS_UP[a][b]
                    if e.iszero():
                        continue
                    for perm in itertools.permutations([a, 2 + b, 4]):
                        self.W[perm] = e
            self.Wb = dict(self.W)
        elif name == "su2_3+3+3":
            # matter = three copies of the spin-1 representation (t_A)^b_c = -i eps_Abc; W = eps_abc phi1 phi2 phi3
            self.nA, self.nR = 3, 9
            eps = {}
            for p in itertools.permutations(range(3)):
                eps[p] = 1 if list(p) in ([0, 1, 2], [1, 2, 0], [2, 0, 1]) else -1
            self.t = [[[ZERO] * 9 for _ in range(9)] for _ in range(3)]
            for A in range(3):
                for blk in (0, 3, 6):
                    for b in range(3):
                        for c in range(3):
                            e = eps.get((A, b, c), 0)
                            if e:
                                self.t[A][blk + b][blk + c] = Q2(0, -e)
            self.C = {p: Q2(v) for p, v in eps.items()}
            self.W = {}
            for (a, b, c), v in eps.items():
                for perm in itertools.permutations([a, 3 + b, 6 + c]):
                    self.W[perm] = Q2(v)
            self.Wb = dict(self.W)
        else:
            raise KeyError(name)
        self.R_is = "R"

    def tensor(self, name, idx):
        if name == "t":
            A, I, J = idx
            return self.t[A][I][J]
        if name == "C":
            return self.C.get(tuple(idx), ZERO)
        if name == "W":
            return self.W.get(tuple(idx), ZERO)
        if name == "Wb":
            return self.Wb.get(tuple(idx), ZERO)
        raise KeyError(name)

    def dim(self, kind):
        return self.nA if kind == "adj" else self.nR

    def evaluate(self, ck, assign, kdim):
        """value of the colour key at fixed free labels (dict label -> int); sums the dummy k over range(kdim)"""
        tot = ZERO
        for kv in range(kdim):
            a = dict(assign)
            a["k"] = kv
            v = ONE
            for f in ck:
                v = v * self.tensor(f[0], [a[l] for l in f[1:]])
                if v.iszero():
                    break
            tot = tot + v
        return tot


def k_kind(ck):
    """kind of the dummy index k from its slot"""
    for f in ck:
        for pos, l in enumerate(f[1:]):
            if l == "k":
                if f[0] == "C" or (f[0] == "t" and pos == 0):
                    return "adj"
                return "R"
    return None


LETTER_KIND = {L: LETTERS[L]["kind"] for L in LETTERS}


def numeric(A, CD, xkind, ykind):
    """two-site object -> dict (Z1, Z2, ix, iy, i1, i2) -> triple, with the colour evaluated"""
    out = {}
    for (ck, z1, z2), trip in A.items():
        kk = k_kind(ck)
        kdim = CD.dim(kk) if kk else 1
        for ix in range(CD.dim(xkind)):
            for iy in range(CD.dim(ykind)):
                for i1 in range(CD.dim(LETTER_KIND[z1])):
                    for i2 in range(CD.dim(LETTER_KIND[z2])):
                        v = CD.evaluate(ck, {"x": ix, "y": iy, "o1": i1, "o2": i2}, kdim)
                        if v.iszero():
                            continue
                        key = (z1, z2, ix, iy, i1, i2)
                        add = [x.scale(v) for x in trip]
                        if key in out:
                            out[key] = [a + b for a, b in zip(out[key], add)]
                        else:
                            out[key] = add
    return {k: v for k, v in out.items() if not all(x.iszero() for x in v)}


def numeric_equal(A, B, CD, xkind, ykind, sym=True):
    if sym:
        A, B = symmetrize(A), symmetrize(B)
    NA, NB = numeric(A, CD, xkind, ykind), numeric(B, CD, xkind, ykind)
    keys = set(NA) | set(NB)
    bad = []
    for k in keys:
        a = NA.get(k, [Poly(), Poly(), Poly()])
        b = NB.get(k, [Poly(), Poly(), Poly()])
        if not all((x - y).iszero() for x, y in zip(a, b)):
            bad.append(k)
    return not bad, bad[:5]


# ----------------------------------------------------------------------------------------------------------------
# predictions: 1/4 K_hol of eq:all-16-general (32 pi^2 s_1 integrand, coincident points, vol R1 = 1/2) in units
# 1/(16 pi^2):  s_1 = (1/(32 pi^2)) (1/2) K_hol = (1/4) K_hol / (16 pi^2)
# ----------------------------------------------------------------------------------------------------------------
def pbis(site, a, ad):
    return bispinor(PV[site], a, ad)


def pbis_up(site, a, ad):
    tot = Poly()
    for bd in range(2):
        e = EPS_UP[ad][bd]
        if not e.iszero():
            tot = tot + pbis(site, a, bd).scale(e)
    return tot


def contracted_pp():
    """p1_{+adot} p2_+^{adot}"""
    tot = Poly()
    for ad in range(2):
        tot = tot + pbis(1, 0, ad) * pbis_up(2, 0, ad)
    return tot


def term(coef, t1, l1, t2, l2, Z1, Z2):
    """coef * T1 T2 (d_{+a} Z1|x1)(d_+^a Z2|x2); Z = BPS letter names; returns two-site object"""
    ck, s = colour_key(t1, l1, t2, l2)
    pp = contracted_pp()
    Z1lc, _ = bps_letter(Z1, P1VEC)
    Z2lc, _ = bps_letter(Z2, P2VEC)
    out = {}
    for a, ca in Z1lc.items():
        for b, cb in Z2lc.items():
            P = (pp * ca * cb).scale(q2(coef) * s)
            out = ts_add(out, {(ck, a, b): [P, Poly(), Poly()]})
    return out


def khol_quarter(X, Y):
    """1/4 K_hol(X, Y) of eq:all-16-general with couplings stripped (g^2 -> 1, g Wbar -> Wbar)"""
    out = {}
    for ln in khol_lines(X, Y):
        out = ts_add(out, ln[1])
    return out


def khol_lines(X, Y):
    """the printed lines of eq:all-16-general: list of (description, 1/4 line as two-site object)"""
    q = Fr(1, 4)
    i, r2 = I_, R2
    T = []
    if (X, Y) == ("phib", "psihat"):
        T = [(i * r2, "t", ["o1", "k", "x"], "t", ["o2", "y", "k"], "c", "c")]
    elif (X, Y) == ("psihat", "phib"):
        T = [(i * r2, "t", ["o1", "x", "k"], "t", ["o2", "k", "y"], "c", "c")]
    elif (X, Y) == ("c", "fhat"):
        T = [(Q2(-4), "C", ["x", "k", "o1"], "C", ["k", "y", "o2"], "c", "c")]
    elif (X, Y) == ("fhat", "c"):
        T = [(Q2(-4), "C", ["k", "x", "o1"], "C", ["y", "k", "o2"], "c", "c")]
    elif (X, Y) == ("phib", "fhat"):
        T = [(Q2(-4), "t", ["o1", "k", "x"], "t", ["y", "o2", "k"], "c", "phib"),
             (Q2(0, 4), "t", ["k", "o1", "x"], "C", ["k", "y", "o2"], "phib", "c")]
    elif (X, Y) == ("fhat", "phib"):
        T = [(Q2(0, -4), "C", ["k", "x", "o1"], "t", ["k", "o2", "y"], "c", "phib"),
             (Q2(4), "t", ["x", "o1", "k"], "t", ["o2", "k", "y"], "phib", "c")]
    elif (X, Y) == ("psihat", "fhat"):
        T = [(Q2(-4), "t", ["o1", "x", "k"], "t", ["y", "k", "o2"], "c", "psihat"),
             (Q2(0, 4), "t", ["k", "x", "o1"], "C", ["k", "y", "o2"], "psihat", "c"),
             (Q2(0, 0, 4), "Wb", ["x", "o1", "k"], "t", ["y", "o2", "k"], "phib", "phib")]
    elif (X, Y) == ("fhat", "psihat"):
        T = [(Q2(0, 4), "C", ["k", "x", "o1"], "t", ["k", "y", "o2"], "c", "psihat"),
             (Q2(-4), "t", ["x", "k", "o1"], "t", ["o2", "y", "k"], "psihat", "c"),
             (Q2(0, 0, -4), "t", ["x", "o1", "k"], "Wb", ["k", "y", "o2"], "phib", "phib")]
    elif (X, Y) == ("psihat", "psihat"):
        T = [(Q2(0, -2), "t", ["o1", "x", "k"], "Wb", ["k", "y", "o2"], "c", "phib"),
             (Q2(0, -2), "Wb", ["x", "o1", "k"], "t", ["o2", "y", "k"], "phib", "c")]
    elif (X, Y) == ("fhat", "fhat"):
        T = [(Q2(4), "C", ["o1", "x", "k"], "C", ["k", "y", "o2"], "fhat", "c"),
             (Q2(-4), "C", ["k", "x", "o1"], "C", ["o2", "y", "k"], "c", "fhat"),
             (Q2(0, 0, 0, -8), "t", ["x", "k", "o1"], "t", ["y", "o2", "k"], "psihat", "phib"),
             (Q2(0, 0, 0, 8), "t", ["x", "o1", "k"], "t", ["y", "k", "o2"], "phib", "psihat")]
    return [(f"{c} {t1}{l1} {t2}{l2} (d {Z1})|x1 (d {Z2})|x2", term(c * q, t1, l1, t2, l2, Z1, Z2), Z1, Z2)
            for c, t1, l1, t2, l2, Z1, Z2 in T]


LETTER_COLOUR = {"c": "adj", "fhat": "adj", "phib": "Rb", "psihat": "R"}


# ----------------------------------------------------------------------------------------------------------------
# pretty printing in bispinor components
# ----------------------------------------------------------------------------------------------------------------
_PB = {}
for site in (1, 2):
    for a in range(2):
        for ad in range(2):
            _PB[(site, a, ad)] = sp.Symbol(f"p{site}_{'+-'[a]}{'+-'[ad]}")
L32 = sp.Symbol("L")      # log(3/2)


def poly_to_bispinor(P):
    """substitute p_mu = (i/2) sigmabar_mu^{adot a} p_{a adot}"""
    subs = {}
    for site, base in ((1, 4), (2, 8)):
        for mu in range(4):
            expr = 0
            for ad in range(2):
                for a in range(2):
                    c = SIGBAR[mu][ad][a]
                    if not c.iszero():
                        expr += sp.I / 2 * c.sym() * _PB[(site, a, ad)]
            subs[base + mu] = sp.expand(expr)
    s_ = sp.Symbol("s")
    tot = 0
    for e, c in P.items():
        term_ = c.sym()
        for v in range(4, 12):
            if e[v]:
                term_ *= subs[v] ** e[v]
        if e[12]:
            term_ *= s_ ** e[12]
        tot += term_
    return sp.expand(tot)


def triple_to_expr(trip):
    """rat + log2 l2 + log3 l3 -> expression in L = log(3/2) if log2 = -log3 parts; else keep log2, log3"""
    r, l2, l3 = [poly_to_bispinor(x) for x in trip]
    if sp.expand(l2 + l3) == 0:
        return sp.expand(r + l3 * L32)
    return sp.expand(r + l2 * sp.Symbol("log2") + l3 * sp.Symbol("log3"))


def ts_pretty(A):
    out = []
    for (ck, z1, z2), trip in sorted(A.items(), key=str):
        out.append({"colour": " ".join(f"{f[0]}[{','.join(f[1:])}]" for f in ck), "Z1(p1)": z1, "Z2(p2)": z2,
                    "coeff": str(triple_to_expr(trip))})
    return out
