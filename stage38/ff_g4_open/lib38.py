#!/usr/bin/env python3
"""Stage 38 / ff_g4_open: helpers for the open-colour order-g^4 analysis of s_1(fhat_A fhat_B).

Reuses (read only) the Stage 36 reader and operator algebra: stage36/ch3_2_3_5/lib36.py (off-shell reader, numeric
su(3) colour, least-squares fits) and ops36.py (tree matrix elements of local operators in engine language).
Engine conventions (Stage 36 README, "Conventions and method"): weight e^S, nabla = d + g[V, .], colour
F_abc = tr(t_a[t_b,t_c]) <-> C^A_BC, kappa <-> delta, C_2 <-> -6, g = 1, units 1/(16 pi^2); the engine computes
s_1(frak f_A frak f_B) = -1/4 s_1(fhat_A fhat_B).  X_adot Y^adot = X_0 Y_1 - X_1 Y_0.
Nothing here writes outside stage38/ff_g4_open/out."""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from checked_matvec import matvec
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S36 = ROOT / "stage36" / "ch3_2_3_5"
sys.path.insert(0, str(S36))
import lib36 as L   # noqa: E402
import ops36 as O   # noqa: E402

OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
R = sp.Rational

EXT3 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
EXT4 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E"), ("V", 3, "G")]
FREE3 = ["A", "B", "C", "D", "E"]
FREE4 = ["A", "B", "C", "D", "E", "G"]
SYMS3 = L.syms_for(EXT3)
SYMS4 = L.syms_for(EXT4)


# ------------------------------------------------------------------------------------------------ data
def load_channel(path, ch):
    return json.load(open(path))[ch]


def is_two_site(ck, free):
    """two-site <=> the operator colours A and B lie in one connected component of the colour network
    (tensors = F's and deltas, joined through shared dummy indices)."""
    Fs, ds = ck
    tens = [tuple(f) for f in Fs] + [tuple(p) for p in ds]
    par = list(range(len(tens)))

    def root(i):
        while par[i] != i:
            i = par[i]
        return i
    for i in range(len(tens)):
        for j in range(i + 1, len(tens)):
            if (set(tens[i]) & set(tens[j])) - set(free):
                par[root(i)] = root(j)
    ia = [i for i, t in enumerate(tens) if "A" in t]
    ib = [i for i, t in enumerate(tens) if "B" in t]
    return root(ia[0]) == root(ib[0])


def split_sites(chdata, free, family_fn=None):
    """{label: {ck: {fin, pole}}} -> one-site total, two-site total, per-family one-/two-site totals"""
    one, two, f1, f2 = {}, {}, {}, {}
    for lab, ent in chdata.items():
        cd = L.to_cdict(ent)
        fam = family_fn(lab) if family_fn else "all"
        for ck, e in cd.items():
            if is_two_site(ck, free):
                two = L.add_cdict(two, {ck: e})
                f2[fam] = L.add_cdict(f2.get(fam, {}), {ck: e})
            else:
                one = L.add_cdict(one, {ck: e})
                f1[fam] = L.add_cdict(f1.get(fam, {}), {ck: e})
    return one, two, f1, f2


def family4(lab):
    """graph families of the order-g^4 channel (Lambda, V, V, V)"""
    seq, terms, _ = lab.split(" :: ")
    vs = seq.split("|") if seq else []
    X = terms.split(",")[0]
    nl_f = "f_nl" in X.replace("Ef_nl", "")
    nl_E = "Ef_nl" in X
    q = "4g" in vs
    if nl_E:
        return "hat-gluon triangle (E_f nl, f nl spectator)"
    if q and nl_f:
        return "quartic-vertex triangle with curvature leg"
    if q:
        return "box with quartic vertex"
    if nl_f:
        return "curvature box (f_nl leg)"
    if len(vs) == 4:
        ngg = vs.count("gg")
        return f"pentagon ({ngg} gaugino + {4 - ngg} three-gluon)"
    return "other"


def family_coarse(fam):
    return "pentagon (4 cubic vertices)" if fam.startswith("pentagon") else fam


def nonbps_norm(cdict, ext, free, syms):
    nb = {ck: L.nonbps_part(e, ext) for ck, e in cdict.items()}
    nb = {ck: e for ck, e in nb.items() if e != 0}
    return L.fit(nb, [], free, syms)[3] if nb else 0.0


# ------------------------------------------------------------------------------------------------ operators
def lin_comb(pairs):
    """sum_k c_k op_k  for scalar operators op_k (functions of an unused label)"""
    def f(_lab=None):
        out = []
        for c, op in pairs:
            out += [(c * k, cc, fs) for (k, cc, fs) in op()]
        return out
    return f


def Vlb():
    """[V_{+a}, lambdabar^a]^lab"""
    def f(lab):
        out = []
        for (a, b), e in O.EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in O.bracket(O.Vp(a), O.lbN(b))(lab)]
        return out
    return f


COL = dict(O.COL2())
C1, C2c, C4, C5 = COL["dAx dBy"], COL["dAy dBx"], COL["F_Axu F_uBy"], COL["F_Ayu F_uBx"]


def T1(col):
    """(nabla_{+a} f)^x lambdabar^{a y}, covariant nabla, full f"""
    return O.eps_pair(lambda a: O.nabla(O.fN(), "+", a), lambda b: O.lbN(b), col)


def T2(col):
    """f^x E^y, full f, covariant E"""
    return O.pair(O.fN(), O.Elam(), col)


def T3(col):
    """V_{+a}^x (nabla_+^a E)^y"""
    return O.eps_pair(lambda a: O.Vp(a), lambda b: O.nabla(O.Elam(), "+", b), col)


def W(col):
    """[V_{+a}, lambdabar^a]^x f^y"""
    return O.pair(Vlb(), O.fN(), col)


def chain(p, q, m):
    """[p|m|q] := F_{A p u} F_{m u v} F_{B q v}"""
    u, v = O.fresh(), O.fresh()
    return [("F", "A", p, u), ("F", "B", q, v), ("F", m, u, v)]


def chain_op(kind, perm):
    """T4ch[perm]: [.|.|.] V_{+a}^x V_+^{a y} E^z ;  Wch[perm]: [.|.|.] V_{+a}^x lambdabar^{a y} f^z ;
    perm = (p, q, m) as letters of x, y, z  (covariant E, full f)"""
    def f(_lab=None):
        out = []
        for (a, b), e in O.EPS.items():
            x, y, z = O.fresh(), O.fresh(), O.fresh()
            lab = dict(zip("xyz", (x, y, z)))
            colour = chain(lab[perm[0]], lab[perm[1]], lab[perm[2]])
            F2 = O.Vp(b) if kind == "T4" else O.lbN(b)
            F3 = O.Elam() if kind == "T4" else O.fN()
            for (k1, c1, f1) in O.Vp(a)(x):
                for (k2, c2, f2) in F2(y):
                    for (k3, c3, f3) in F3(z):
                        out.append((e * k1 * k2 * k3, colour + c1 + c2 + c3, f1 + f2 + f3))
        return out
    return f


PERMS = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]


def pred_one_site():
    """-1/4 [s_1(fhat_A) fhat_B + fhat_A s_1(fhat_B)] at c = Phi^dd = 0, all orders, with s07:eq:s1f:
    s_1(fhat_B) = -(g^2C_2/8pi^2) E_B + (g^3C_2/32pi^2) C_BDE V^E lambdabar^D
    -> engine units: -3 E_B - 3/4 [V_{+a}, lambdabar^a]_B   (C_2 -> -6, x(-1/4), x16pi^2)"""
    return lin_comb([(-3, T2(C1)), (-3, T2(C2c)), (R(-3, 4), W(C1)), (R(-3, 4), W(C2c))])


G2_TWO_SITE = [(R(-1, 2), "T1", "c4"), (R(-1, 2), "T1", "c5"), (R(-2, 3), "T2", "c4"), (R(-2, 3), "T2", "c5"),
               (R(1, 12), "T3", "c4"), (R(1, 12), "T3", "c5")]
G3_T4CH = [(R(1, 16), "xzy"), (R(-1, 16), "yzx"), (R(-1, 16), "zxy"), (R(1, 16), "zyx")]
G3_WCH = [(R(-1, 4), "yzx"), (R(1, 4), "zyx")]
_TF = {"T1": T1, "T2": T2, "T3": T3}
_CF = {"c4": C4, "c5": C5}


def pred_two_site(parts=("g2", "T4ch", "Wch")):
    """nabla-covariant completion of [g^2 two-site kernel + T4ch + Wch] (Stage 36 g^2/g^3 fits, engine units)"""
    pairs = []
    if "g2" in parts:
        pairs += [(c, _TF[t](_CF[col])) for c, t, col in G2_TWO_SITE]
    if "T4ch" in parts:
        pairs += [(c, chain_op("T4", p)) for c, p in G3_T4CH]
    if "Wch" in parts:
        pairs += [(c, chain_op("W", p)) for c, p in G3_WCH]
    return lin_comb(pairs)


# ------------------------------------------------------------------------------------------------ generic quartic basis
PAIRINGS = {"P1": (0, 1, 2, 3), "P2": (0, 2, 3, 1), "P3": (0, 3, 1, 2),   # (lb.V_j)(V_k.V_l), letters 0=lb, 1..3=V
            "Q1": (0, 1, 2, 3), "Q2": (0, 2, 1, 3)}                     # Q: lb with the 1st / 2nd V, rest in order


def quartic(colour_fn, pairing):
    """sum eps eps  T(c,d,e,g) lambdabar^c V^d V^e V^g with the pairing (lb . V_j)(V_k . V_l) of dotted indices"""
    i, j, k, l = PAIRINGS[pairing]

    def f(_lab=None):
        labs = [O.fresh() for _ in range(4)]
        out = []
        for (a, b), e1 in O.EPS.items():
            for (c, d), e2 in O.EPS.items():
                comp = [None] * 4
                comp[i], comp[j], comp[k], comp[l] = a, b, c, d
                letters = [O.lbN(comp[0]), O.Vp(comp[1]), O.Vp(comp[2]), O.Vp(comp[3])]
                terms = [(e1 * e2, colour_fn(*labs), [])]
                for Lt, lb in zip(letters, labs):
                    terms = [(k0 * k1, c0 + c1, f0 + f1) for (k0, c0, f0) in terms for (k1, c1, f1) in Lt(lb)]
                out += terms
        return out
    return f


def comb(order):
    """colour chain A - o1 - o2 - o3 - o4 - B:  F_{A o1 u1} F_{u1 o2 u2} F_{u2 o3 u3} F_{u3 o4 B};
    order = permutation of the letter slots (0 = lambdabar, 1..3 = V)"""
    def col(*labs):
        u1, u2, u3 = O.fresh(), O.fresh(), O.fresh()
        o = [labs[s] for s in order]
        return [("F", "A", o[0], u1), ("F", u1, o[1], u2), ("F", u2, o[2], u3), ("F", u3, o[3], "B")]
    return col


def split_col(sideA, sideB):
    """one-site colour F_{A s t} F_{B r w} with letter slots sideA = (s, t), sideB = (r, w)"""
    def col(*labs):
        return [("F", "A", labs[sideA[0]], labs[sideA[1]]), ("F", "B", labs[sideB[0]], labs[sideB[1]])]
    return col


def K_basis():
    """canonical basis of the two-site g^4 structures (dimension 8 = 4 chain positions of lambdabar x 2 independent
    spinor pairings after Schouten):  K[k,j] = eps^{ab} eps^{cd} F_{A o1 u1} F_{u1 o2 u2} F_{u2 o3 u3} F_{u3 o4 B}
    lambdabar_a V_b V_c V_d  with lambdabar at chain position k (1..4), the V's at the other positions in chain
    order V1, V2, V3; lambdabar contracted with V_j (j = 1, 2), the remaining two V's contracted in chain order."""
    out = []
    for k in range(4):
        order = [1, 2, 3]
        order.insert(k, 0)
        for j, pr in [(1, "Q1"), (2, "Q2")]:
            out.append((f"K[{k + 1},{j}]", quartic(comb(tuple(order)), pr)))
    return out


# ------------------------------------------------------------------------------------------------ numerics
class Space:
    """vectorize cdicts on one common (monomial x colour sample) grid"""

    def __init__(self, free, syms, nsample=900, seed=38):
        self.free, self.syms = free, syms
        self.sample = L.colour_sample(len(free), nsample, seed)
        self.mi = {}

    def vec(self, cd):
        return L.vectorize(cd, self.free, self.sample, self.syms, self.mi)

    def flat(self, v):
        ns, nm = len(self.sample), len(self.mi)
        y = np.zeros(nm * ns, dtype=complex)
        for m, x in v.items():
            y[self.mi[m] * ns:(self.mi[m] + 1) * ns] = x
        return y

    def mat(self, cds):
        vs = [self.vec(c) for c in cds]
        return np.array([self.flat(v) for v in vs]).T


def independent_columns(A, tol=1e-9):
    """greedy column selection (in the given order) of a maximal independent set"""
    keep = []
    Q = np.zeros((A.shape[0], 0), dtype=complex)
    for k in range(A.shape[1]):
        v = A[:, k]
        w = v.copy()
        for _ in range(2):
            if Q.shape[1]:
                w = w - matvec(Q, matvec(Q.conj().T, w))
        if np.linalg.norm(w) > tol * max(1.0, np.linalg.norm(v)):
            keep.append(k)
            Q = np.hstack([Q, (w / np.linalg.norm(w))[:, None]])
    return keep


def lstsq(A, y):
    r, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - matvec(A, r)
    return r, float(np.linalg.norm(res)), float(np.abs(res).max()) if res.size else 0.0


def qs(z, den=20000):
    return str(L.qround(z, den=den))
