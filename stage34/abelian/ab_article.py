#!/usr/bin/env python3
"""Stage 34 / abelian: compare every model (full gl(N), u(1)^N Cartan, gl(2)+gl(1)) with the article's kernel
eq:all-16-general, evaluated with the colour tensors of the model's gauge algebra h acting on R = gl(N).

Realization (exact, explicit matrices).  Basis E_A = E_ij of gl(N), trace dual E^A = E_ji.  For the gauge algebra h
(spanned by matrix units) and R = gl(N) with the adjoint action:
    C^A_{BC}  = tr(E^A [E_B, E_C])          (A, B, C in h),
    (t_A)^I_J = tr(E^I [E_A, E_J])          (A in h; I, J in gl(N)),
    Wbar^{IJK} = ybar ( tr(E^I E^J E^K) + tr(E^I E^K E^J) )      (Wbar = (ybar/3) tr(phibar^3), phibar = phibar_I E^I).
Letters: engine letter at colour (i,j) is the coefficient of E_ij, i.e. index (i,j) for the upper-index letters
c^A, psihat^I and index (j,i) for the lower-index letters phibar_I, fhat_A.  The article's terms (C111, as printed in
eq:all-16-general) are listed in TERMS with their internal index type ('v' adjoint = gauge line, restricted to h;
'm' matter = gl(N), unrestricted).

For each (pair, output channel) the engine class (s_1 sign applied) must equal  lambda * (article tensor sum) * EPSBC
with ONE constant lambda per (pair, channel, term) across all configurations and all models.  The constants then
encode the letter normalizations and the colour conventions (t = t0 ad, C = c0 f, Wbar sign); the script reports them
and tests their factorization.  Writes out/article_compare.json.
"""
from pathlib import Path
import itertools, json
import sympy as sp

import ab_analysis as AA

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
g, yb = AA.g, AA.yb
s2 = sp.sqrt(2)
UPPER = {"c", "be"}


def basis(N):
    return [(i, j) for i in range(N) for j in range(N)]


def E(ij, N):
    m = sp.zeros(N)
    m[ij[0], ij[1]] = 1
    return m


def dual(ij):
    return (ij[1], ij[0])


class Tens:
    def __init__(self, N, allowed):
        self.N = N
        self.R = basis(N)
        self.H = [A for A in basis(N) if allowed(A)]
        self._c, self._t, self._w = {}, {}, {}

    def C(self, A, B, Cc):
        k = (A, B, Cc)
        if k not in self._c:
            N = self.N
            self._c[k] = (E(dual(A), N) * (E(B, N) * E(Cc, N) - E(Cc, N) * E(B, N))).trace()
        return self._c[k]

    def t(self, A, I, J):
        k = (A, I, J)
        if k not in self._t:
            N = self.N
            self._t[k] = (E(dual(I), N) * (E(A, N) * E(J, N) - E(J, N) * E(A, N))).trace()
        return self._t[k]

    def W(self, I, J, K):
        k = (I, J, K)
        if k not in self._w:
            N = self.N
            a, b, c = E(dual(I), N), E(dual(J), N), E(dual(K), N)
            self._w[k] = yb * ((a * b * c).trace() + (a * c * b).trace())
        return self._w[k]


# (X, Y) -> list of (E1, E2, coefficient, internal type, tensor(T, I, J, P, Q, sum_index_range))
def TERMS():
    I_ = sp.I
    return {
        ("g", "be"): [("c", "c", I_ * s2 * g**2, "m", lambda T, I, J, P, Q, K: T.t(P, K, I) * T.t(Q, J, K))],
        ("be", "g"): [("c", "c", I_ * s2 * g**2, "m", lambda T, I, J, P, Q, K: T.t(P, I, K) * T.t(Q, K, J))],
        ("c", "b"): [("c", "c", -4 * g**2, "v", lambda T, I, J, P, Q, F: T.C(I, F, P) * T.C(F, J, Q))],
        ("b", "c"): [("c", "c", -4 * g**2, "v", lambda T, I, J, P, Q, F: T.C(F, I, P) * T.C(J, F, Q))],
        ("g", "b"): [("c", "g", -4 * g**2, "m", lambda T, I, J, P, Q, L: T.t(P, L, I) * T.t(J, Q, L)),
                     ("g", "c", 4 * I_ * g**2, "v", lambda T, I, J, P, Q, F: T.t(F, P, I) * T.C(F, J, Q))],
        ("b", "g"): [("c", "g", -4 * I_ * g**2, "v", lambda T, I, J, P, Q, F: T.C(F, I, P) * T.t(F, Q, J)),
                     ("g", "c", 4 * g**2, "m", lambda T, I, J, P, Q, L: T.t(I, P, L) * T.t(Q, L, J))],
        ("be", "b"): [("c", "be", -4 * g**2, "m", lambda T, I, J, P, Q, L: T.t(P, I, L) * T.t(J, L, Q)),
                      ("be", "c", 4 * I_ * g**2, "v", lambda T, I, J, P, Q, F: T.t(F, I, P) * T.C(F, J, Q)),
                      ("g", "g", -4 * s2 * g, "m", lambda T, I, J, P, Q, M: T.W(I, P, M) * T.t(J, Q, M))],
        ("b", "be"): [("c", "be", 4 * I_ * g**2, "v", lambda T, I, J, P, Q, F: T.C(F, I, P) * T.t(F, J, Q)),
                      ("be", "c", -4 * g**2, "m", lambda T, I, J, P, Q, L: T.t(I, L, P) * T.t(Q, J, L)),
                      ("g", "g", 4 * s2 * g, "m", lambda T, I, J, P, Q, M: T.t(I, P, M) * T.W(M, J, Q))],
        ("be", "be"): [("c", "g", 2 * I_ * g, "m", lambda T, I, J, P, Q, M: T.t(P, I, M) * T.W(M, J, Q)),
                       ("g", "c", 2 * I_ * g, "m", lambda T, I, J, P, Q, M: T.W(I, P, M) * T.t(Q, J, M))],
        ("b", "b"): [("b", "c", 4 * g**2, "v", lambda T, I, J, P, Q, F: T.C(P, I, F) * T.C(F, J, Q)),
                     ("c", "b", -4 * g**2, "v", lambda T, I, J, P, Q, F: T.C(F, I, P) * T.C(Q, J, F)),
                     ("be", "g", -8 * s2 * I_ * g**2, "m", lambda T, I, J, P, Q, M: T.t(I, M, P) * T.t(J, Q, M)),
                     ("g", "be", 8 * s2 * I_ * g**2, "m", lambda T, I, J, P, Q, M: T.t(I, P, M) * T.t(J, M, Q))],
    }


def idx(letter, colour):
    return tuple(colour) if letter in UPPER else dual(tuple(colour))


def article_value(T, X, Y, cfg, e1, e2):
    """sum of the article's terms for channel (e1, e2) at this configuration, or 0; external gauge indices must lie in h"""
    tot = 0
    for E1, E2, coef, typ, fn in TERMS().get((X, Y), []):
        if (E1, E2) != (e1, e2):
            continue
        I, J = idx(X, cfg["X"]), idx(Y, cfg["Y"])
        P, Q = idx(E1, cfg["p1"]), idx(E2, cfg["p2"])
        rng = T.H if typ == "v" else T.R
        tot += coef * sum(fn(T, I, J, P, Q, K) for K in rng)
    return sp.expand(tot)


def main():
    runs = AA.load_all()
    rows = {}
    ratio = {}
    for model, (N, allowed) in AA.MODELS.items():
        T = Tens(N, allowed)
        for (X, Y, cfgname), r in sorted(runs.items()):
            eng = AA.model_total(r, model, "G0")
            if eng is None:
                continue
            sign = -1 if r["odd_source_eta"] else 1
            cfg = {k: tuple(v) for k, v in r["colours"].items()}
            chans = set(eng)
            for E1, E2, *_ in TERMS().get((X, Y), []):
                if (E1 in AA.GAUGE_LETTERS and not allowed(cfg["p1"])) or (E2 in AA.GAUGE_LETTERS and not allowed(cfg["p2"])):
                    continue
                chans.add(f"{E1} {E2}")
            for ch in sorted(chans):
                e1, e2 = ch.split()
                a = article_value(T, X, Y, cfg, e1, e2)
                ev = sp.expand(sign * eng.get(ch, 0))
                key = (X, Y, ch)
                rows.setdefault(key, []).append({"model": model, "config": cfgname, "engine": str(ev), "article": str(a)})
                if a != 0:
                    lam = sp.simplify(ev / (a * AA.EPSBC))
                    ratio.setdefault(key, set()).add(sp.nsimplify(lam))
    rep = {}
    ok_all = True
    for key in sorted(rows):
        lams = ratio.get(key, set())
        # consistency: engine == lam * article * EPSBC for every row (including article = 0 -> engine = 0)
        lam = next(iter(lams)) if len(lams) == 1 else None
        good = lam is not None and all(
            sp.expand(sp.sympify(rw["engine"], locals=AA.LOC) - lam * sp.sympify(rw["article"], locals=AA.LOC) * AA.EPSBC) == 0
            for rw in rows[key])
        zero_ok = (not lams) and all(sp.sympify(rw["engine"], locals=AA.LOC) == 0 for rw in rows[key])
        ok_all &= good or zero_ok
        rep[" ".join(key)] = {"lambda (engine = lambda * article * EPSBC)": str(lam) if lam is not None else
                              (sorted(str(x) for x in lams) if lams else "article and engine zero" if zero_ok else "MISMATCH"),
                              "one constant fits all configurations and models": good or zero_ok,
                              "rows": len(rows[key]), "models": sorted({rw["model"] for rw in rows[key]}),
                              "nonzero rows": sum(1 for rw in rows[key] if sp.sympify(rw["engine"], locals=AA.LOC) != 0)}
    out = {"all (pair, channel) consistent": ok_all, "per pair and channel": rep}
    (OUT / "article_compare.json").write_text(json.dumps(out, indent=1) + "\n")
    print("all consistent:", ok_all)
    for k, v in rep.items():
        print(k, v["lambda (engine = lambda * article * EPSBC)"], v["one constant fits all configurations and models"],
              v["nonzero rows"], "/", v["rows"], v["models"])


if __name__ == "__main__":
    main()
