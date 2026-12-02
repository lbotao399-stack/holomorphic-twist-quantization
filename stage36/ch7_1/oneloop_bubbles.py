#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- the 2 -> 1 part of u_{1,t} (marked bubbles) and the two bubble terms of the one-loop transport
relation on a letter pair x = X Y:

  [s_0, u_1] x |_{2->2} = Q u_1^{2->2} x - u_1^{2->2}(Q x) + s_0^{(1)}(u_1^{2->1} x) - u_1^{2->1}(s_0^{(1)} x).

Bubble routing (as c135_bubbles): line A carries q (O letter at -q, vertex leg at +q), line B carries q + p (vertex leg
at -(q+p), O letter at +(q+p)); the vertex output carries p.  Kernels and the Wick rule are those of oneloop_u1.py.
Finite parts of the marked bubbles: with tau_A q^2 + tau_B (q+p)^2 = T (q - q0)^2 + T x_A x_B p^2, q0 = -x_B p,
the eps^0 term is the n = s term of e^{-T delta} (s = number of Gaussian pairings), integrated over the one uncut
proper time with the weight of the marked line.
s_0^{(1)}: the bilinear part of the classical differential, s_0^{(1)} Z = + {S_3, Z}_0 (contact antibracket with the
cubic terms, the engine's sign rules), the contracted vertex leg at minus the momentum of Z.
"""
import sys, itertools
from pathlib import Path
from fractions import Fraction as Fr
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from oneloop_u1 import *                     # noqa
from c135_graphs import _par, contract, subst_k, vneg, vadd, QVEC, P1VEC, P2VEC, right_remove, left_remove
import sympy as sp

u_ = INT.u


def _mfact(beta):
    m = Fr(1)
    for b in beta:
        if b % 2:
            return None
        m *= Fr(INT._dfact(b - 1), 2 ** (b // 2))
    return m


_BI = {}


def bubble_J(kind, a, b):
    """kind in ('K_A,Pp_B', 'K_B,Pp_A', 'R_A', 'R_B'); integrand tau_A^a tau_B^b T^-(a+b+2) with the weight"""
    key = (kind, a, b)
    if key in _BI:
        return _BI[key]
    M = a + b + 2
    if kind == "K_A,Pp_B":
        G = u_ ** (b + 1) * (1 + u_) ** (-M) - (u_ ** (b + 1 - M) if a == 0 else 0)
    elif kind == "K_B,Pp_A":
        G = u_ ** (a + 1) * (u_ + 1) ** (-M) - (u_ ** (a + 1 - M) if b == 0 else 0)
    elif kind == "R_A":
        G = u_ ** b * (1 + u_) ** (-M)
    elif kind == "R_B":
        G = u_ ** a * (u_ + 1) ** (-M)
    val = INT._int_1_oo(sp.together(G))
    l2, l3 = val.coeff(INT.LOG2), val.coeff(INT.LOG3)
    rat = sp.expand(val - l2 * INT.LOG2 - l3 * INT.LOG3)
    out = tuple(Fr(int(sp.Rational(z).p), int(sp.Rational(z).q)) for z in (rat, l2, l3))
    _BI[key] = out
    return out


def integrate_bubble(num, kind, pvec):
    """num: Poly in q (vars 0..3) and p's; pvec: the bubble output momentum p as 4 Polys (in p1, p2).  Returns
    (rat, log2, log3) Polys."""
    xA, xB = sp.symbols("xA xB")
    psym = sp.symbols("pp0:4")
    out = [Poly(), Poly(), Poly()]
    byq = {}
    for e, c in num.items():
        byq.setdefault(e[:4], Poly())[(0, 0, 0, 0) + e[4:]] = c
    psq = sum(x * x for x in psym)
    for alpha, cpol in byq.items():
        tot = sp.Integer(0)
        for beta in itertools.product(*[range(0, a + 1, 2) for a in alpha]):
            m = _mfact(beta)
            s = sum(beta) // 2
            coef = sp.Rational(m.numerator, m.denominator)
            for a_, b_ in zip(alpha, beta):
                coef *= sp.binomial(a_, b_)
            mono = sp.Integer(1)
            for mu in range(4):
                mono *= (-xB * psym[mu]) ** (alpha[mu] - beta[mu])
            n = s
            tot += coef * mono * (-xA * xB * psq) ** n / sp.factorial(n)
        P = sp.Poly(sp.expand(tot), xA, xB, *psym)
        for mon, c in P.terms():
            a, b = mon[0], mon[1]
            pe = mon[2:]
            vals = bubble_J(kind, a, b)
            # p-monomial -> Poly in p1, p2 through pvec
            pm = Poly.const(ONE)
            for mu in range(4):
                for _ in range(pe[mu]):
                    pm = pm * pvec[mu]
            cc = Fr(int(sp.Rational(c).p), int(sp.Rational(c).q))
            prod = cpol * pm
            for idx, val in enumerate(vals):
                if val != 0:
                    out[idx] = out[idx] + prod.scale(Q2(cc * val))
    return out


# ----------------------------------------------------------------------------------------------------------------
# Wick evaluation of one bubble on a sequence of O letters (with spectators)
# ----------------------------------------------------------------------------------------------------------------
def bubble_graphs(E, Oseq, iu0, iu1, mom, kinds, extra=None):
    """Oseq: list of (letter, coefPoly, colour label); letters iu0 (line A, at -q) and iu1 (line B, at q+p) are
    contracted with one cubic vertex.  mom: momentum of each spectator (by index).  kinds: (kernel on A, kernel on B).
    Returns list of (numerator Poly, tensors, outputs [(letter, label, momkey)], order sign applied)."""
    KA, KB = QVEC, mom["kB"]
    LM = {"kA": KA, "-kA": vneg(KA), "kB": KB, "-kB": vneg(KB)}
    res = []
    for ti, T in enumerate(E.terms):
        for a, b in itertools.permutations(range(3), 2):
            e = 3 - a - b
            seq = [(L, ("o", i)) for i, (L, _, _) in enumerate(Oseq)] + [(T.letters[i], ("v", i)) for i in range(3)]
            legs = {"A": (("o", iu0), ("v", a)), "B": (("v", b), ("o", iu1))}
            legmom = {("o", iu0): "-kA", ("v", a): "kA", ("v", b): "-kB", ("o", iu1): "kB"}
            names = {"A": kinds[0], "B": kinds[1]}
            order = ("A", "B") if kinds[0] in ("K", "dG") else ("B", "A")
            sign, kern, ok = 1, Poly.const(1), True
            for line in order:
                name = names[line]
                la, lb = legs[line]
                ia = next(i for i, z in enumerate(seq) if z[1] == la)
                ib = next(i for i, z in enumerate(seq) if z[1] == lb)
                if E.TPAR[name] and _par(seq, 0, min(ia, ib)) % 2:
                    sign = -sign
                s, left, right, seq = contract(seq, la, lb)
                sign *= s
                N = E.T[name].get((left[0], right[0]))
                if N is None:
                    ok = False
                    break
                kern = kern * subst_k(N, LM[legmom[right[1]]])
            if not ok:
                continue
            lm = [None] * 3
            lm[a], lm[b], lm[e] = KA, vneg(KB), mom["p"]
            num = kern * T.momentum_factor(lm)
            for i, (L, c, _) in enumerate(Oseq):
                num = num * c
            num = num.scale(sign)
            if num.iszero():
                continue
            labs = [None] * 3
            labs[a], labs[b], labs[e] = Oseq[iu0][2], Oseq[iu1][2], "zb"
            tens = [(T.colour[0], [labs[i] for i in T.colour[1]])]
            outs = []
            for L, tag in seq:
                if tag[0] == "v":
                    outs.append((L, "zb", "p"))
                else:
                    outs.append((L, Oseq[tag[1]][2], mom[tag[1]]))
            res.append((num, tens, outs, T.name))
    return res


def s0_bilinear(E, Z, Zmom, momA, momB):
    """s_0^{(1)} Z = + {S_3, Z}_0 for the letter Z at momentum Zmom (4 Polys): list of (coef Poly, tensor, (L1, L2))
    with L1 at momA, L2 at momB (in the order of the cubic term); tensor labels: contracted 'zs', outputs 'a1', 'a2'"""
    out = []
    for ti, T in enumerate(E.terms):
        for i in range(3):
            w = omega(T.letters[i], Z)
            if w.iszero():
                continue
            Vseq = [(T.letters[j], ("v", j)) for j in range(3)]
            s1, A = right_remove(Vseq, i)
            rest = [j for j in range(3) if j != i]
            lm = [None] * 3
            lm[i] = vneg(Zmom)
            lm[rest[0]], lm[rest[1]] = momA, momB
            c = T.momentum_factor(lm).scale(w * s1)
            if c.iszero():
                continue
            labs = [None] * 3
            labs[i], labs[rest[0]], labs[rest[1]] = "zs", "a1", "a2"
            out.append((c, (T.colour[0], [labs[j] for j in T.colour[1]]), (A[0][0], A[1][0])))
    return out
