"""Stage 15: tables of the chain brackets B_n for the holomorphic and the physical letters.

Rule (planar, matrix-valued letters, letters at one point):
   tr(... X_0 X_1 ... X_n ...)  ->  kappa^n / (n! n! (n+1)!)  sum B_n  (eps^{ij} d_i (x) d_j)^n  tr(... E E' ...)
"""
import itertools, json, os
import sympy as sp

OUT = os.path.dirname(os.path.abspath(__file__))
lam, I = sp.Symbol("lambda"), sp.I
MODELS = {
    "holomorphic": (
        {"c": {("c", "c"): 1}, "gamma": {("c", "gamma"): 1, ("gamma", "c"): -1},
         "beta": {("c", "beta"): 1, ("beta", "c"): 1, ("gamma", "gamma"): lam},
         "b": {("c", "b"): 1, ("b", "c"): -1, ("gamma", "beta"): 1, ("beta", "gamma"): -1}},
        {("c", "b"): 1, ("b", "c"): -1, ("gamma", "beta"): 1, ("beta", "gamma"): -1}),
    "physical": (
        {"c": {("c", "c"): 1}, "phib": {("c", "phib"): 1, ("phib", "c"): -1},
         "psi1": {("c", "psi1"): 1, ("psi1", "c"): 1, ("phib", "phib"): -lam},
         "F": {("c", "F"): 1, ("F", "c"): -1, ("phib", "psi1"): -I, ("psi1", "phib"): I}},
        {("c", "F"): I, ("F", "c"): -I, ("phib", "psi1"): -1, ("psi1", "phib"): 1}),
}


def chain(letters, S, BR):
    cur = {}
    for (E, U), a in S[letters[0]].items():
        cur[(E, U)] = cur.get((E, U), 0) + a
    for L in letters[1:]:
        nxt = {}
        for (E, U), a in cur.items():
            for (V, W), b_ in S[L].items():
                if (U, V) in BR:
                    nxt[(E, W)] = nxt.get((E, W), 0) + a * b_ * BR[(U, V)]
        cur = nxt
    return {k: sp.expand(v) for k, v in cur.items() if sp.expand(v) != 0}


log = {}
for name, (S, BR) in MODELS.items():
    for n in (2, 3):
        tab = {}
        for word in itertools.product(S, repeat=n + 1):
            r = chain(word, S, BR)
            if r:
                tab[" ".join(word)] = "  ".join(f"({v}) {a} {b_}" for (a, b_), v in sorted(r.items(), key=str))
        log[f"{name}: B_{n}, number of non-zero words of {n + 1} letters"] = len(tab)
        if n == 2:
            log[f"{name}: B_2"] = tab
        else:
            log[f"{name}: B_3, gauge letters only"] = {k: v for k, v in tab.items()
                                                      if set(k.split()) <= {"c", "b", "F"}}
for k, v in log.items():
    if isinstance(v, dict):
        print(k)
        for kk, vv in v.items():
            print("    ", kk, "->", vv)
    else:
        print(k, ":", v)
json.dump(log, open(os.path.join(OUT, "tables_Qn.json"), "w"), indent=1, default=str)
