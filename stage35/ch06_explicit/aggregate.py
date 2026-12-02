#!/usr/bin/env python3
"""Stage 35: aggregate the per-graph output of pergraph.py into physical graphs and express every output in
holomorphic/antiholomorphic spinor components of the external momenta.

A physical graph = (gauge, cut line m, species on the six leg ends), where the species forgets the Lorentz
components (V0..V3 -> V, dotted components of lambdabar, psibar -> one species) and, on an UNCUT operator leg, the
component of the letter (psi_+ and Fbar^dd of psihat_+ form one line; this is the article's convention, e.g.
the split-gauge line P(psihat_+, psibar) = -i k_+ D).  On a CUT operator leg the component is kept
(Gamma_{O,psi_+} vs Gamma_{O,Fbar^dd}).

Momenta: b_mu (p1), c_mu (p2) are rewritten through bp_a = sigma^mu_{+a} b_mu, bm_a = sigma^mu_{-a} b_mu
(and cp, cm); the engine's index a = 1, 2 is the dotted index (engine '+dot' = 1).

Library use: load(path) -> list of aggregated graphs with sympy coefficients.
"""
from pathlib import Path
import json, re, sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage23"))
import manuscript_free as free  # noqa: E402

SIG = free.source.SIG
B = sp.symbols("b0:4")
C = sp.symbols("c0:4")
g, y, yb, L32 = sp.symbols("g y ybar log3_2")
bp = sp.symbols("bp1 bp2")
bm = sp.symbols("bm1 bm2")
cp = sp.symbols("cp1 cp2")
cm = sp.symbols("cm1 cm2")


def full_sub(V, plus, minus):
    eqs = [sp.Eq(plus[a], sum(SIG[mu][0, a] * V[mu] for mu in range(4))) for a in range(2)] + \
          [sp.Eq(minus[a], sum(SIG[mu][1, a] * V[mu] for mu in range(4))) for a in range(2)]
    sol = sp.solve(eqs, V, dict=True)[0]
    return {v: sp.expand(sol[v]) for v in V}


SUBF = {**full_sub(B, bp, bm), **full_sub(C, cp, cm)}
LOCALS = {str(s): s for s in list(B) + list(C) + [g, y, yb]}
LOCALS["I"] = sp.I

SPECIES = {}
for n in ["V0", "V1", "V2", "V3"]:
    SPECIES[n] = "V"
for n in ["bar_lambda_dot+", "bar_lambda_dot-"]:
    SPECIES[n] = "lbar"
for n in ["bar_psi_dot+", "bar_psi_dot-"]:
    SPECIES[n] = "psibar"
for n in ["lambda_+", "lambda_-", "D", "c", "cprime", "Bprime", "phi", "psi_+", "psi_-", "F", "bar_phi", "bar_F"]:
    SPECIES[n] = n


def species(name):
    anti = name.endswith("^ddagger")
    base = name[:-len("^ddagger")] if anti else name
    s = SPECIES[base]
    return s + "^dd" if anti else s


LETTER_NAME = {"c": "c", "b": "fhat", "g": "phibar", "be": "psihat", "l1": "lbar", "l2": "lbar"}


def parse(s):
    return sp.expand(sp.sympify(s, locals=LOCALS).subs(SUBF, simultaneous=True))


def graph_key(gr, X, Y):
    """species signature of a graph; uncut operator legs carry the letter name"""
    m = gr["cut"]
    l1, l2, l3 = gr["legs"]["line1"], gr["legs"]["line2"], gr["legs"]["line3"]
    sp_ = lambda s: species(s.split("@")[0])
    o1 = sp_(l1[0]) if m == 1 else LETTER_NAME[X]
    o3 = sp_(l3[1]) if m == 3 else LETTER_NAME[Y]
    return (gr["gauge"], m, o1, sp_(l1[1]), sp_(l2[0]), sp_(l2[1]), sp_(l3[0]), o3)


def load(path):
    r = json.loads(Path(path).read_text())
    X, Y = r["pair"][0], r["pair"][2]
    agg = {}
    for gr in r["graphs"]:
        k = graph_key(gr, X, Y)
        d = agg.setdefault(k, {})
        for part, w in (("rational", 1), ("log(3/2)", L32), ("1/eps", sp.Symbol("inv_eps"))):
            for t in gr[part]:
                f = tuple(t["fields"])
                d[f] = sp.expand(d.get(f, 0) + w * parse(t["coefficient"]))
    out = []
    for k, d in agg.items():
        d = {f: v for f, v in d.items() if v != 0}
        if d:
            out.append({"key": k, "terms": d})
    return r, out


def describe_key(k):
    gauge, m, o1, i1a, i1b, i2a, i2b, o3 = k
    return f"{gauge} cut{m}: L1 {o1}-{i1a} | L2 {i1b}-{i2a} | L3 {i2b}-{o3}"


if __name__ == "__main__":
    r, out = load(sys.argv[1])
    for gr in sorted(out, key=lambda x: (x["key"][0], x["key"][1], str(x["key"]))):
        print(describe_key(gr["key"]))
        for f, v in gr["terms"].items():
            print("     ", f, sp.factor(v))
    print("bubbles", r.get("bubbles"))
