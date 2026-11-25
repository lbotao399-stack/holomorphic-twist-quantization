"""Stage 7: the auxiliary fields F, Fbar, D as an ultralocal contractible sector
of the UNTWISTED free complexes.  If the physical gauge fixing operator is
block diagonal with G = q^2 h on that sector (h constant), the pushforward of
stage 3 applies and relates the off-shell and on-shell formulations exactly."""
import sys, os, json
OUT = os.path.dirname(os.path.abspath(__file__))
for sub in ("stage1", "stage2"):
    sys.path.insert(0, os.path.join(OUT, "..", sub))
import sympy as sp
from setup2 import symbolic
from bvlin import Q

q2 = sum(x**2 for x in Q)
log = {}


def study(label, sym, aux):
    M, G, Ms, n = sym["Mbv"], sym["G"].applyfunc(sp.expand), sym["Ms"], sym["n"]
    rest = [i for i in range(n) if i not in aux]
    zero = lambda X: all(sp.expand(e) == 0 for e in X)
    r = {}
    r["free differential does not mix auxiliary and other coordinates"] = zero(M.extract(aux, rest)) and zero(M.extract(rest, aux))
    r["gauge fixing operator does not mix them"] = zero(G.extract(aux, rest)) and zero(G.extract(rest, aux))
    Ma, Ga = M.extract(aux, aux), G.extract(aux, aux)
    h = (Ga / q2).applyfunc(sp.cancel)
    const = all(e.free_symbols.isdisjoint(set(Q)) for e in h) and all(e.free_symbols.isdisjoint(set(Q)) for e in Ma)
    r["on the auxiliary block G = q^2 h with h and the differential constant"] = const
    if const:
        k = len(aux)
        r["h is a contracting homotopy: M h + h M = 1, h^2 = 0"] = zero(Ma * h + h * Ma - sp.eye(k)) and zero(h * h)
    r["the linear chiral supercharge has auxiliary legs"] = not (zero(Ms.extract(aux, rest)) and zero(Ms.extract(rest, aux)))
    log[label] = r
    print(f"\n== {label}")
    for kk, v in r.items():
        print(f"   {kk:74s} {v}")


study("chiral multiplet, auxiliary F, Fbar", symbolic("chiral"), [3, 7, 11, 15])
study("vector multiplet, Lorenz-Feynman gauge, auxiliary D", symbolic("vector", gauge="lorenz"), [8, 20])
study("vector multiplet, half-supersymmetric gauge, auxiliary D", symbolic("vector"), [8, 20])
json.dump(log, open(os.path.join(OUT, "check_aux.json"), "w"), indent=1)
