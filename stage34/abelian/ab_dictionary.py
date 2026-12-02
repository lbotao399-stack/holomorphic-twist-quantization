#!/usr/bin/env python3
"""Stage 34 / abelian: does ONE dictionary map the engine onto the printed kernel eq:all-16-general on every pair?

Input: out/article_compare.json (ab_article.py): per (pair, channel) the constant lambda with
    engine class = lambda * (article term in the explicit realization) * (bp1 cp2 - bp2 cp1).
Model of the dictionary: engine letter X_eng = a_X X_art (outputs scale by 1/a_E), (t_A)_art = tau * t_real,
C_art = gam * C_real, Wbar_art = om * Wbar_real, and one overall U (units, Fourier and orientation conventions):
    lambda(X, Y -> E1, E2) = U a_X a_Y / (a_E1 a_E2) * tau^{n_t} gam^{n_C} om^{n_W},   a_g := 1.
Every unknown is written 2^k i^p (all lambdas are of this form); the exponents k are solved over Q, the phases p by
search over Z/4.  Writes out/dictionary.json.
"""
from pathlib import Path
import itertools, json
import sympy as sp

import ab_article as AR

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
UNK = ["U", "a_c", "a_b", "a_be", "tau", "gam", "om"]


COUNTS = {  # (n_t, n_C, n_W) of each printed term of eq:all-16-general
    ("g", "be", "c", "c"): (2, 0, 0), ("be", "g", "c", "c"): (2, 0, 0),
    ("c", "b", "c", "c"): (0, 2, 0), ("b", "c", "c", "c"): (0, 2, 0),
    ("g", "b", "c", "g"): (2, 0, 0), ("g", "b", "g", "c"): (1, 1, 0),
    ("b", "g", "c", "g"): (1, 1, 0), ("b", "g", "g", "c"): (2, 0, 0),
    ("be", "b", "c", "be"): (2, 0, 0), ("be", "b", "be", "c"): (1, 1, 0), ("be", "b", "g", "g"): (1, 0, 1),
    ("b", "be", "c", "be"): (1, 1, 0), ("b", "be", "be", "c"): (2, 0, 0), ("b", "be", "g", "g"): (1, 0, 1),
    ("be", "be", "c", "g"): (1, 0, 1), ("be", "be", "g", "c"): (1, 0, 1),
    ("b", "b", "b", "c"): (0, 2, 0), ("b", "b", "c", "b"): (0, 2, 0),
    ("b", "b", "be", "g"): (2, 0, 0), ("b", "b", "g", "be"): (2, 0, 0),
}


def term_counts(X, Y, E1, E2):
    nt, nc, nw = COUNTS[(X, Y, E1, E2)]
    return {"tau": nt, "gam": nc, "om": nw}


def exps(X, Y, E1, E2):
    e = {u: 0 for u in UNK}
    e["U"] = 1
    for L, s in ((X, 1), (Y, 1), (E1, -1), (E2, -1)):
        if L != "g":
            e["a_" + L] += s
    e.update(term_counts(X, Y, E1, E2))
    return e


def decompose(lam):
    """lam = r * 2^k * i^p with r odd rational -> (r, k, p)"""
    lam = sp.nsimplify(lam)
    for p in range(4):
        v = sp.nsimplify(lam / sp.I**p)
        if v.is_rational and v > 0:
            num, den = sp.fraction(v)
            k = 0
            while num % 2 == 0:
                num //= 2
                k += 1
            while den % 2 == 0:
                den //= 2
                k -= 1
            return sp.Rational(num, den), k, p
    raise ValueError(lam)


def main():
    data = json.load(open(OUT / "article_compare.json"))["per pair and channel"]
    eqs = []
    for key, v in data.items():
        lam = v["lambda (engine = lambda * article * EPSBC)"]
        if lam in ("article and engine zero",) or isinstance(lam, list) or lam == "MISMATCH":
            continue
        X, Y, E1, E2 = key.split()
        eqs.append((key, exps(X, Y, E1, E2), decompose(sp.sympify(lam))))
    # magnitudes
    ks = sp.symbols("k_" + " k_".join(UNK))
    kmap = dict(zip(UNK, ks))
    lin = [sum(e[u] * kmap[u] for u in UNK) - k for _, e, (r, k, p) in eqs]
    ksol = sp.solve(lin, ks, dict=True)
    odd_ok = all(r == 1 for _, _, (r, k, p) in eqs)
    # phases over Z/4
    psol = None
    for ps in itertools.product(range(4), repeat=len(UNK)):
        pm = dict(zip(UNK, ps))
        if all((sum(e[u] * pm[u] for u in UNK) - p) % 4 == 0 for _, e, (r, k, p) in eqs):
            psol = pm
            break
    rep = {"equations": len(eqs), "odd parts all 1": odd_ok,
           "magnitude exponents solvable": bool(ksol), "magnitude solution": {str(k): str(v) for k, v in ksol[0].items()} if ksol else None,
           "phase exponents solvable over Z/4": psol is not None, "one phase solution": psol,
           "equations used": {key: {"exponents": e, "lambda = r 2^k i^p": [str(r), k, p]} for key, e, (r, k, p) in eqs}}
    (OUT / "dictionary.json").write_text(json.dumps(rep, indent=1, default=str) + "\n")
    print(json.dumps({k: v for k, v in rep.items() if k != "equations used"}, indent=1, default=str))


if __name__ == "__main__":
    main()
