#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- the one-loop transport u_{1,t} from graphs, in the Chapter 5 conventions (C135), with the
validated one-loop engine of stage36/ch6_0_3 (c135_*.py), along the two affine families of lem:gauges.

Family over Omega^*([0,1]) of a segment (1-t) Q_0 + t Q_1 (README, Section 2):
    P~ = P_t + sigma_P dt P'_t,   P'_t = QGF_t dG int l K_l dl,   dG = Q_1 - Q_0,
    K~ = K + sigma_R dt R_t,      R_t(l) = dG l K_l.
u_{1,t} = dt-coefficient of the one-loop cut formula eq:s1-master-workflow with these kernels:
    (Pp)  a cut triangle with P'_t on one uncut line (weight l on that line),
    (R)   a triangle whose cut line carries R_t(eps) (weight eps, no K_0 subtraction).
Kernels of operators: <u(-k) v(k)>_A = s_|A|(u) {conj v, v} [A u(-k)]_{conj v} D_A(k), with s_1(u) = (-1)^{|u|+1}
(c135 prop_numerator, A odd) and s_0(u) = (-1)^{|u|} (A even; for A = id this is Delta(ab) = (-1)^{|a|}{a,b}).
An odd kernel (A even: the heat kernel K and P') is contracted with the extra sign (-1)^{sum of parities left of the
pair}.  Every convention is checked, not assumed:
  (k1) the Wick form of the heat-kernel cut reproduces the engine's antibracket cut, graph by graph, up to one sign
       per cut line (fixes the bracket normalisation);
  (k2) <Q(ab)>_{P'} = c k^2 <ab>_{dG} on every letter pair (the numerator of eq:Pt-prime-homotopy), c = +-1;
  (k3) the one-loop transport relation  d_t Theta_t = Q u_{1,t} - u_{1,t} Q  on the two-site outputs.
Proper-time integrals: as c135_integrals, with the weight of the marked line (finite part = the r = 1 Gaussian terms).
"""
import sys, json, time, itertools
from pathlib import Path
from fractions import Fraction as Fr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage36" / "ch6_0_3"))
from c135_twosite import *                     # noqa
from c135_graphs import (TriangleEngine, integrate, subst_k, LINEMOM, K1, K2, K3, vneg, right_remove,
                         left_remove, contract, colour_key, SPECIES, _par)
import c135_integrals as INT
import sympy as sp

CH71 = Path(__file__).resolve().parent            # (HERE is overwritten by the c135 star imports)
OUT = CH71 / "out"
# keep the c135 integral cache inside this folder: never write into stage36/ch6_0_3
INT.CACHE = OUT / "integral_cache_c135.json"
INT._TABLE = None
OPS = gauge_family_ops(1)


# ----------------------------------------------------------------------------------------------------------------
# operators of a segment
# ----------------------------------------------------------------------------------------------------------------
def segment_ops(fam):
    Q0, Q1 = (OPS["Qstd"], OPS["Qmid"]) if fam == "t" else (OPS["Qmid"], OPS["Qsplit"])
    Gt = family_op(fam, OPS)
    dG = op_sum(Q1, Q0, coeffs=[1, -1])
    Gp = op_compose(Gt, dG)
    return Gt, dG, Gp


def ident(x, k):
    return lc_term(x, ONE)


def kernel_numerator(A, parA, u, v, k):
    mk = [kk.scale(-1) for kk in k]
    c = A(u, mk).get(conj(v))
    if c is None:
        return Poly()
    s = (ONE if par(u) == 1 else -ONE) if parA == 1 else (ONE if par(u) == 0 else -ONE)
    w = ONE if isfield(v) else -ONE
    return c.scale(s * w)


def kernel_table(A, parA):
    K = [Poly.var(i) for i in range(4)]
    mK = [x.scale(-1) for x in K]
    T = {}
    for u in LETTERS:
        for cv in A(u, mK):
            v = conj(cv)
            N = kernel_numerator(A, parA, u, v, K)
            if not N.iszero():
                T[(u, v)] = N
    return T


def check_k2(fam):
    """<Q a, b>' + eps_a <a, Q b>' = c k^2 <a b>_dG  (a at -k, b at +k) for every letter pair"""
    Gt, dG, Gp = segment_ops(fam)
    Q = QOP
    K = [Poly.var(i) for i in range(4)]
    mK = [x.scale(-1) for x in K]
    # Fixed momenta. Compute each nonzero numerator once for both sign tests.
    table_p, table_d = kernel_table(Gp, 0), kernel_table(dG, 1)
    zero = Poly()
    Np = lambda a, b: table_p.get((a, b), zero)
    Nd = lambda a, b: table_d.get((a, b), zero)
    qa = {a: Q(a, mK) for a in LETTERS}
    qb = {b: Q(b, K) for b in LETTERS}
    k2 = ksq(K)
    res = {}
    for epsrule in ("(-1)^|a|", "-(-1)^|a|"):
        cvals, bad = set(), 0
        for a in LETTERS:
            Qa = qa[a]
            for b in LETTERS:
                Qb = qb[b]
                lhs = Poly()
                for L, c in Qa.items():
                    lhs = lhs + c * Np(L, b)
                ea = (-1 if par(a) else 1) * (1 if epsrule == "(-1)^|a|" else -1)
                for L, c in Qb.items():
                    lhs = lhs + (c * Np(a, L)).scale(ea)
                rhs = k2 * Nd(a, b)
                if rhs.iszero():
                    if not lhs.iszero():
                        bad += 1
                    continue
                e0 = next(iter(rhs))
                cc = lhs.get(e0, ZERO) / rhs[e0]
                if not (lhs - rhs.scale(cc)).iszero():
                    bad += 1
                else:
                    cvals.add(str(cc))
        res[epsrule] = {"bad pairs": bad, "c values": sorted(cvals)}
    return res


# ----------------------------------------------------------------------------------------------------------------
# marked triangle engine
# ----------------------------------------------------------------------------------------------------------------
class MarkedEngine(TriangleEngine):
    """TriangleEngine with optional extra kernels: Wick heat-kernel cut ('W'), P' mark, R cut."""

    def __init__(self, fam):
        Gt, dG, Gp = segment_ops(fam)
        super().__init__(Gt, tag=fam)
        self.T = {"P": self.P, "dG": kernel_table(dG, 1), "Pp": kernel_table(Gp, 0), "K": kernel_table(ident, 0)}
        self.TPAR = {"P": 0, "dG": 0, "Pp": 1, "K": 1}         # parity of the kernel (odd: K, P')
        self._kc = {}

    def kern(self, name, u, v, momkey):
        key = (name, u, v, momkey)
        if key not in self._kc:
            N = self.T[name].get((u, v))
            self._kc[key] = None if N is None else subst_k(N, LINEMOM[momkey])
        return self._kc[key]

    def linked_any(self, u, v):
        return any((u, v) in T or (v, u) in T for T in self.T.values())

    def graph_w(self, m, Xc, Yc, e1, e2, kinds):
        """all three lines as Wick contractions: kinds = {line: kernel name}; sequence O V1 V2 (the order of
        e^{hbar dP}(O e^{-S/hbar})); odd kernels with the extra sign.  Returns numerator, colour key, outputs."""
        x, cx = Xc
        y, cy = Yc
        T1, T2 = self.terms[e1[0]], self.terms[e2[0]]
        _, iA, iB, iE = e1
        _, jA, jB, jE = e2
        seq = [(x, ("o", 0)), (y, ("o", 1))] + [(T1.letters[i], ("v1", i)) for i in range(3)] + \
              [(T2.letters[i], ("v2", i)) for i in range(3)]
        legs = {1: (("o", 0), ("v1", iA)), 2: (("v1", iB), ("v2", jA)), 3: (("v2", jB), ("o", 1))}
        legmom = {("o", 0): "-k1", ("o", 1): "k3", ("v1", iA): "k1", ("v1", iB): "-k2",
                  ("v2", jA): "k2", ("v2", jB): "-k3"}
        sign, kern = 1, Poly.const(1)
        for line in (m,) + tuple(l for l in (1, 2, 3) if l != m):
            la, lb = legs[line]
            ia = next(i for i, z in enumerate(seq) if z[1] == la)
            ib = next(i for i, z in enumerate(seq) if z[1] == lb)
            name = kinds[line]
            if self.TPAR[name]:
                if _par(seq, 0, min(ia, ib)) % 2:
                    sign = -sign
            s, left, right, seq = contract(seq, la, lb)
            sign *= s
            Pv = self.kern(name, left[0], right[0], legmom[right[1]])
            if Pv is None:
                return None
            kern = kern * Pv
        assert len(seq) == 2
        if seq[0][1][0] == "v2":
            if par(seq[0][0]) * par(seq[1][0]) % 2:
                sign = -sign
            seq = [seq[1], seq[0]]
        out1, out2 = seq[0][0], seq[1][0]
        num = (kern * cx * cy * self.vertex_factor(1, *e1) * self.vertex_factor(2, *e2)).scale(sign)
        lab1 = [None] * 3
        lab1[iA], lab1[iB], lab1[iE] = "x", "k", "o1"
        lab2 = [None] * 3
        lab2[jA], lab2[jB], lab2[jE] = "k", "y", "o2"
        t1, sl1 = T1.colour
        t2, sl2 = T2.colour
        ck, cs = colour_key(t1, [lab1[i] for i in sl1], t2, [lab2[i] for i in sl2])
        if ck is None:
            return None
        return num.scale(cs), ck, out1, out2

    def pair_kinds(self, Xlc, Ylc, m, kinds, mode="w"):
        """sum over graphs for one cut line m; mode 'w' = Wick form with kernel names kinds, 'e' = engine cut"""
        res = {}
        E1 = list(itertools.chain.from_iterable(self.V1.values()))
        if mode == "w":
            Tk = {l: self.T[kinds[l]] for l in (1, 2, 3)}
            lk = lambda l, a, b: (a, b) in Tk[l] or (b, a) in Tk[l]
        else:
            lk = lambda l, a, b: self.linked(a, b, l == m) or self.linked(b, a, l == m)
        for x, cx in Xlc.items():
            for e1 in E1:
                L1 = self.terms[e1[0]].letters
                if not lk(1, x, L1[e1[1]]):
                    continue
                for y, cy in Ylc.items():
                    for e2 in E1:
                        L2 = self.terms[e2[0]].letters
                        if not lk(2, L1[e1[2]], L2[e2[1]]) or not lk(3, L2[e2[2]], y):
                            continue
                        if mode == "e":
                            g = self.graph(m, (x, cx), (y, cy), e1, e2)
                            if g is None:
                                continue
                            num, ck, o1, o2, _ = g
                        else:
                            g = self.graph_w(m, (x, cx), (y, cy), e1, e2, kinds)
                            if g is None:
                                continue
                            num, ck, o1, o2 = g
                        if num.iszero():
                            continue
                        kk = (ck, o1, o2)
                        res[kk] = res[kk] + num if kk in res else num
        return {k: v for k, v in res.items() if not v.iszero()}


# ----------------------------------------------------------------------------------------------------------------
# proper-time integrals with a marked line
# ----------------------------------------------------------------------------------------------------------------
u_ = INT.u
_JM = {}


def Jmark(m, mk, j, k):
    """int_{[1,oo)^2} [tau_mk tau2^j tau3^k T^-(j+k+3)]_{tau_m=1} - [.]_{tau_m=0}   (mk != m: P' mark)
       int_{[1,oo)^2} [tau2^j tau3^k T^-(j+k+3)]_{tau_m=1}                         (mk == m: R cut, weight 1)"""
    key = (m, mk, j, k)
    if key in _JM:
        return _JM[key]
    e = [0, 0, j, k]                   # exponents of tau1, tau2, tau3 (index 1..3)
    if mk != m:
        e[mk] += 1
    M = j + k + 3
    unc = [i for i in (1, 2, 3) if i != m]
    a, b = e[unc[0]], e[unc[1]]
    G = u_ ** a * INT._F_inner(b, M, 1 + u_)
    if mk != m and e[m] == 0:
        G -= u_ ** a * INT._F_inner(b, M, u_)
    val = INT._int_1_oo(G)
    l2, l3 = val.coeff(INT.LOG2), val.coeff(INT.LOG3)
    rat = sp.expand(val - l2 * INT.LOG2 - l3 * INT.LOG3)
    out = tuple(Fr(int(sp.Rational(z).p), int(sp.Rational(z).q)) for z in (rat, l2, l3))
    _JM[key] = out
    return out


_TM = {}


def table_marked(alpha, m, mk):
    key = (tuple(alpha), m, mk)
    if key in _TM:
        return _TM[key]
    P = INT._xpoly_terms(alpha, 1)
    res = {}
    for mon, c in P.terms():
        j, k = mon[0], mon[1]
        pe = tuple(mon[2:])
        cc = Fr(int(sp.Rational(c).p), int(sp.Rational(c).q))
        jv = Jmark(m, mk, j, k)
        old = res.get(pe, (Fr(0), Fr(0), Fr(0)))
        res[pe] = tuple(o + cc * x for o, x in zip(old, jv))
    res = {e: v for e, v in res.items() if any(v)}
    _TM[key] = res
    return res


def integrate_marked(num, m, mk):
    byq = {}
    for e, c in num.items():
        byq.setdefault(e[:4], Poly())[(0, 0, 0, 0) + e[4:]] = c
    out = [Poly(), Poly(), Poly()]
    for a, cpol in byq.items():
        for pe, vals in table_marked(a, m, mk).items():
            mono = Poly()
            mono[(0, 0, 0, 0) + tuple(pe) + (0,)] = ONE
            prod = cpol * mono
            for idx, val in enumerate(vals):
                if val != 0:
                    out[idx] = out[idx] + prod.scale(Q2(val))
    return out


def two_site(res, integ):
    A = {}
    for kk, num in res.items():
        A = ts_add(A, {kk: integ(num)})
    return ts_clean(A)


def s_derivative(A):
    out = {}
    for k, trip in A.items():
        new = []
        for P in trip:
            Q = Poly()
            for e, c in P.items():
                if e[12]:
                    ee = e[:12] + (e[12] - 1,)
                    Q = Q + Poly({ee: c * Q2(e[12])})
            new.append(Q)
        out[k] = new
    return ts_clean(out)
