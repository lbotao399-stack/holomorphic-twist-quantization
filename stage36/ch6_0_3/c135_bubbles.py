#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- one-vertex (two-line) cut bubbles, at the level of the loop numerator.

  (a) 2 -> 1 bubbles on O = X Y: both letters contracted with one cubic vertex V (one line cut via {V, O}_Kcheck,
      the other a propagator); output = the third leg of V.
  (b) f_{++}^{(2)} bubbles at order g^2: O = X f^(2)_{++,B} with f^(2)_{++}^B = (g/2) C_{BDE} V_{+a}^D V_+^{a E}
      (kappa = delta), (b1) both V_+ contracted with V, X spectator; (b2) X and one V_+ contracted with V, the other
      V_+ spectator.  Prop. allentries(2) claims every such bubble vanishes before integration.
Routing: line A carries q (O letter at -q, vertex leg at +q), line B carries q + p1 (vertex leg at -(q+p1), O letter at
+(q+p1)), vertex output at p1, O spectators at p2.  Value = + Wick_P({V, O}_Kcheck) (one propagator, no -S/hbar).
Returns numerators summed per (cut line, output letters, colour key); a bubble vanishes before integration iff its
numerator is identically zero.
"""
import sys, itertools
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_core import *            # noqa
from c135_action import *          # noqa
from c135_graphs import TriangleEngine, LINEMOM, vadd, vneg, QVEC, P1VEC, P2VEC, right_remove, left_remove, \
    contract, colour_key, canon_tensor, subst_k

KA = QVEC
KB = vadd(QVEC, P1VEC)
LM = {"kA": KA, "-kA": vneg(KA), "kB": KB, "-kB": vneg(KB)}


class BubbleEngine(TriangleEngine):
    def propB(self, u, v, momkey):
        key = (u, v, momkey, "B")
        if key not in self._pcache:
            N = self.P.get((u, v))
            self._pcache[key] = None if N is None else subst_k(N, LM[momkey])
        return self._pcache[key]

    def bubble(self, Oletters, Ocoef, Olabels, Ocolour, iu0, iu1):
        """Oletters: list of letters of the O monomial (in order); Ocoef: Poly (momenta already substituted);
        Olabels: colour label of each O letter; Ocolour: None or (tensor, [labels]) of O's own tensor;
        iu0 -> line A, iu1 -> line B.  Returns dict (cutline, outputs tuple, colour key) -> numerator Poly."""
        out = {}
        Oseq = [(L, ("o", i)) for i, L in enumerate(Oletters)]
        legmomO = {("o", iu0): "-kA", ("o", iu1): "kB"}
        for ti, T in enumerate(self.terms):
            for a, b in itertools.permutations(range(3), 2):
                e = 3 - a - b
                for cutline in ("A", "B"):
                    ucut, vcut = (iu0, a) if cutline == "A" else (iu1, b)
                    w = omega(T.letters[vcut], Oletters[ucut])
                    if w.iszero():
                        continue
                    other_u, other_v = (iu1, b) if cutline == "A" else (iu0, a)
                    if (Oletters[other_u], T.letters[other_v]) not in self.P and \
                            (T.letters[other_v], Oletters[other_u]) not in self.P:
                        continue
                    Vseq = [(T.letters[i], ("v", i)) for i in range(3)]
                    s1, A = right_remove(Vseq, vcut)
                    iO = next(i for i, x in enumerate(Oseq) if x[1] == ("o", ucut))
                    s2, B = left_remove(Oseq, iO)
                    seq = A + B
                    sign = s1 * s2
                    legmom = dict(legmomO)
                    legmom[("v", a)] = "kA"
                    legmom[("v", b)] = "-kB"
                    s3, left, right, rest = contract(seq, ("v", other_v), ("o", other_u))
                    sign *= s3
                    P = self.propB(left[0], right[0], legmom[right[1]])
                    if P is None:
                        continue
                    lm = [None] * 3
                    lm[a], lm[b], lm[e] = KA, vneg(KB), P1VEC
                    num = (P * Ocoef * T.momentum_factor(lm)).scale(w * sign)
                    if num.iszero():
                        continue
                    # colour: vertex slots (numeric evaluation later; tensors kept as label lists)
                    lab = [None] * 3
                    lab[a], lab[b], lab[e] = Olabels[iu0], Olabels[iu1], "o1"
                    t1, sl1 = T.colour
                    tens = [(t1, tuple(lab[i] for i in sl1))]
                    if Ocolour is not None:
                        tens.append((Ocolour[0], tuple(Ocolour[1])))
                    outs = tuple((x[0], Olabels[x[1][1]] if x[1][0] == "o" else "o1") for x in rest)
                    key = (cutline, outs, tuple(tens), T.name)
                    out[key] = out.get(key, Poly()) + num
        return {k: v for k, v in out.items() if not v.iszero()}


def two_to_one(engine, X, Y):
    Xlc, _ = bps_letter(X, vneg(KA))
    Ylc, _ = bps_letter(Y, KB)
    tot = {}
    for x, cx in Xlc.items():
        for y, cy in Ylc.items():
            r = engine.bubble([x, y], cx * cy, ["x", "y"], None, 0, 1)
            for k, v in r.items():
                tot[k] = tot.get(k, Poly()) + v
    return {k: v for k, v in tot.items() if not v.iszero()}


def f2_monomials(kvecs=None):
    """f^(2)_{++}^y = 1/2 C_{y D E} V_{+a}^D V_+^{a E} = 1/2 C eps^{a b} V_{+a} V_{+b}: list of (coef, mu, nu)"""
    out = []
    for ad in range(2):
        for bd in range(2):
            e = EPS_UP[ad][bd]
            if e.iszero():
                continue
            for mu in range(4):
                for nu in range(4):
                    c = SIG[mu][0][ad] * SIG[nu][0][bd] * e * Q2(Fr(1, 2))
                    if not c.iszero():
                        out.append((c, mu, nu))
    return out


def f2_bubbles(engine, X, slot):
    """O = X f2 (slot='Y': X first) or f2 X (slot='X'); returns summed numerators of types (b1), (b2)"""
    res = {}
    Xlc_spect, _ = bps_letter(X, P2VEC)
    for c, mu, nu in f2_monomials():
        # (b1): both V's to the vertex, X spectator at p2
        for x, cx in Xlc_spect.items():
            if slot == "Y":
                letters, labels, iu0, iu1 = [x, f"V{mu}", f"V{nu}"], ["x", "d1", "d2"], 1, 2
            else:
                letters, labels, iu0, iu1 = [f"V{mu}", f"V{nu}", x], ["d1", "d2", "y"], 0, 1
            r = engine.bubble(letters, cx.scale(c), labels, ("C", ["y" if slot == "Y" else "x", "d1", "d2"]), iu0, iu1)
            for k, v in r.items():
                kk = ("b1",) + k
                res[kk] = res.get(kk, Poly()) + v
        # (b2): X and one V to the vertex, the other V spectator (at p2)
        for which in (0, 1):
            Vin, Vsp = (mu, nu) if which == 0 else (nu, mu)
            if slot == "Y":
                Xlc, _ = bps_letter(X, vneg(KA))
                for x, cx in Xlc.items():
                    letters = [x, f"V{mu}", f"V{nu}"]
                    labels = ["x", "d1", "o2"] if which == 0 else ["x", "o2", "d1"]
                    iu1 = 1 if which == 0 else 2
                    r = engine.bubble(letters, cx.scale(c), labels, ("C", ["y"] + labels[1:]), 0, iu1)
                    for k, v in r.items():
                        kk = ("b2",) + k
                        res[kk] = res.get(kk, Poly()) + v
            else:
                Xlc, _ = bps_letter(X, KB)
                for x, cx in Xlc.items():
                    letters = [f"V{mu}", f"V{nu}", x]
                    labels = ["d1", "o2", "y"] if which == 0 else ["o2", "d1", "y"]
                    iu0 = 0 if which == 0 else 1
                    r = engine.bubble(letters, cx.scale(c), labels, ("C", ["x"] + labels[:2]), iu0, 2)
                    for k, v in r.items():
                        kk = ("b2",) + k
                        res[kk] = res.get(kk, Poly()) + v
    return {k: v for k, v in res.items() if not v.iszero()}


def numeric_sum(res, CD, kinds):
    """sum numerators over graphs after numeric colour evaluation; kinds: label -> 'adj'/'R' for free labels.
    Free labels: x, y, o1, o2; all other labels are summed (dummies)."""
    out = {}
    for key, num in res.items():
        typ = key[0] if key[0] in ("b1", "b2") else ""
        rest = key[1:] if typ else key
        cutline, outs, tens, tname = rest
        free = sorted({l for _, ls in tens for l in ls if l in ("x", "y", "o1", "o2")})
        dummies = sorted({l for _, ls in tens for l in ls if l not in ("x", "y", "o1", "o2")})
        def kind_of(l):
            for tn, ls in tens:
                for pos, ll in enumerate(ls):
                    if ll == l:
                        return "adj" if (tn == "C" or (tn == "t" and pos == 0)) else "R"
        ranges = [range(CD.dim(kind_of(l))) for l in free + dummies]
        for vals in itertools.product(*[range(CD.dim(kind_of(l))) for l in free]):
            tot = ZERO
            for dv in itertools.product(*[range(CD.dim(kind_of(l))) for l in dummies]):
                a = dict(zip(free + dummies, list(vals) + list(dv)))
                v = ONE
                for tn, ls in tens:
                    v = v * CD.tensor(tn, [a[l] for l in ls])
                    if v.iszero():
                        break
                tot = tot + v
            if tot.iszero():
                continue
            k = (typ, cutline, outs, tuple(zip(free, vals)))
            out[k] = out.get(k, Poly()) + num.scale(tot)
    return {k: v for k, v in out.items() if not v.iszero()}
