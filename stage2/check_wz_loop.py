"""Stage 2: one-loop spot check in the interacting Wess-Zumino model, W ~ Phi^3.

For a theory with linear supersymmetry the dressing theorem gives
J^tw[L] = I[L](xi=0), and the twisted QME reduces to Q_s I_n[L] = 0.
Here the one-loop two-point integrand (heat-regulated propagators, external
momentum p, loop momentum k, all rational) is computed by exact Wick
contraction on the modes {+-p, +-k, +-(k+p)} and tested for Q_s-invariance.
The common regulator factor C(k) C(k+p) multiplies every term and is set to 1.
"""
import json, time
from fractions import Fraction as Fr
from setup2 import *

P = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
K = (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
Lm = tuple(a + b for a, b in zip(K, P))
MODES = [P, neg(P), K, neg(K), Lm, neg(Lm)]
INTERNAL = [K, neg(K), Lm, neg(Lm)]
GC, GCB = Fr(2, 3), Fr(5, 7)                # couplings g and gbar
FLD = dict(phi=0, psi1=1, psi2=2, F=3, phib=4, psib1=5, psib2=6, Fb=7)
log = {}


def main(break_F_line=False):
    sym = symbolic("chiral")
    S, idx = mode_space(sym, MODES)
    n = sym["n"]
    g = lambda name, m: idx[m] * n + FLD[name]
    triples = [(a, b, c) for a in MODES for b in MODES for c in MODES
               if all(a[i] + b[i] + c[i] == 0 for i in range(4))]
    plus = [t for t in triples if sorted(t) == sorted((P, K, neg(Lm)))]
    minus = [t for t in triples if sorted(t) == sorted((neg(P), neg(K), Lm))]
    assert len(plus) == 6 and len(minus) == 6 and len(triples) == 12

    def vertex(names, signs, tri):
        """sum over momentum triples of sign * z(names[0],m1) z(names[1],m2) z(names[2],m3)"""
        out = {}
        for nm, sg in zip(names, signs):
            for (a, b, c) in tri:
                acc = {(): gq(sg)}
                for name, m in zip(nm, (a, b, c)):
                    acc = S.mul(acc, {(g(name, m),): gq(1)})
                out = S.add(out, acc)
        return out

    Qs = S.derivation(lift(sym, "Ms", MODES, idx), 1)
    V1 = lambda tri: vertex([("F", "phi", "phi")], [1], tri)
    V2 = lambda tri: vertex([("phi", "psi1", "psi2"), ("phi", "psi2", "psi1")], [1, -1], tri)
    V1b = lambda tri: vertex([("Fb", "phib", "phib")], [1], tri)
    V2b = lambda tri: vertex([("phib", "psib1", "psib2"), ("phib", "psib2", "psib1")], [1, -1], tri)

    def ratio(A, B):
        """a with Q_s(A + a B) = 0, or None"""
        XA, XB = Qs(A), Qs(B)
        m = next(iter(XB))
        a = gq(0) - XA.get(m, gq(0)) / XB[m]
        return a if not S.add(XA, S.scale(a, XB)) else None

    a2 = ratio(V1(triples), V2(triples))
    b2 = ratio(V1b(triples), V2b(triples))
    r = {"chiral vertex F phi^2 + a2 phi psi psi is Q_s-invariant with a2": repr(a2),
         "antichiral vertex Fb phib^2 + b2 phib psib psib is Q_s-invariant with b2": repr(b2)}
    assert a2 is not None and b2 is not None

    I3 = lambda tri: S.add(S.scale(GC, S.add(V1(tri), S.scale(a2, V2(tri)))),
                           S.scale(GCB, S.add(V1b(tri), S.scale(b2, V2b(tri)))))
    IA, IB = I3(plus), I3(minus)
    r["Q_s I_3 = 0"] = not Qs(S.add(IA, IB))

    Delta0 = S.laplacian(1)
    TG = lift(sym, "G", MODES, idx, only=INTERNAL)
    if break_F_line:                     # control: a regulator that treats F differently
        for m in INTERNAL:
            for name in ("F", "Fb"):
                col = TG[g(name, m)]
                TG[g(name, m)] = {i: v * 2 for i, v in col.items()}
    DG = S.derivation(TG, 1)
    Qbv = S.derivation(lift(sym, "Mbv", MODES, idx), 1)
    dG0 = lambda p: S.scale(Fr(-1, 2), S.add(DG(Delta0(p)), Delta0(DG(p))))
    # fix the sign of the contraction by [Q_BV, d_G] = sum_m m^2 Delta_0^(m) on a k-mode pair
    ksq = sum(x * x for x in K)
    a_phi = idx[K] * n + sym["nf"] + FLD["phi"]
    probe = {tuple(sorted((a_phi, g("phib", K)))): gq(1)}     # phi^+(k) phib(k): Q_BV phi^+ ~ k^2 phib
    val = S.sub(Qbv(dG0(probe)), dG0(Qbv(probe)))
    ref = S.scale(ksq, Delta0(probe))
    sgn = 1 if not S.sub(val, ref) else -1
    assert not S.sub(S.scale(sgn, val), ref), "cannot normalize the contraction operator"
    dG = lambda p: S.scale(sgn, dG0(p))

    W = S.scale(Fr(1, 2), dG(dG(S.mul(IA, IB))))          # (1/4) d_P^2 (I_3^2), cross terms only
    ext = set()
    for m in (P, neg(P)):
        ext |= {idx[m] * n + j for j in range(n)}
    r["sign s in d_P = s * (-1/2){G C, Delta_0}"] = sgn
    r["one-loop two-point integrand is nonzero and purely external"] = bool(W) and all(set(mo) <= ext and len(mo) == 2 for mo in W)
    r["number of monomials in the integrand"] = len(W)
    r["Q_s (one-loop two-point integrand) = 0"] = not Qs(W)

    # proportional to the free kinetic action at momentum p ?
    m, pos, sub = free_action(sym, P, idx, (0, 0))
    Sfree = {}
    for (i, j), c in m.S.items():
        cv = sp.nsimplify(sp.sympify(c).subs(sub))
        a, b = pos[i], pos[j]
        if cv == 0 or a not in ext or b not in ext:
            continue
        if max(a % n, b % n) >= sym["nf"]:
            continue                                        # field-only part
        if a == b:
            mono, s = (a, a), 1
        else:
            s, mono = S.mmul((a,), (b,))
        Sfree[mono] = Sfree.get(mono, gq(0)) + gq(sp.expand(cv)) * s
    Sfree = S.clean(Sfree)
    mo = next(iter(W))
    A = W[mo] / Sfree[mo] if mo in Sfree else None
    r["integrand = A * (free kinetic action at p), A"] = repr(A) if A is not None and not S.sub(W, S.scale(A, Sfree)) else "not proportional"
    return r


if __name__ == "__main__":
    t0 = time.time()
    log["heat-regulated propagators"] = main()
    log["control: F line with a different regulator"] = main(break_F_line=True)
    for lab, r in log.items():
        print(f"\n== {lab}")
        for k, v in r.items():
            print(f"   {k:74s} {v}")
    json.dump(log, open("check_wz_loop.json", "w"), indent=1)
    print(f"\n{time.time()-t0:.1f}s")
