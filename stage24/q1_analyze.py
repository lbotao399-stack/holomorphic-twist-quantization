#!/usr/bin/env python3
"""Stage 24: read q1_pairs.py outputs and extract the class of s_1 on holomorphic zero-form legs.

For each gauge (G0 standard, GS split):
  * class: the pi-projection of the external legs, restricted to the four zero-form letters c, b (=lambda_-),
    g (=bar_phi), be (=psi_+ coordinate of the beta column), with external momenta restricted to holomorphic
    components (k_{-a} = 0); written in b_a = p1_{+a}, c_a = p2_{+a};
  * the class must be the same in both gauges and free of log(3/2);
  * raw output: numbers of rational, log(3/2), 1/eps terms and the gauge difference (an s_0-exact term).
"""
from pathlib import Path
import json, re, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage23"))
import manuscript_free as free

SIG = free.source.SIG
B = sp.symbols("b0:4"); C = sp.symbols("c0:4"); Q = sp.symbols("q0:4")
g, y, yb = sp.symbols("g y ybar")
bp = sp.symbols("bp1 bp2"); bm = sp.symbols("bm1 bm2"); cp = sp.symbols("cp1 cp2"); cm = sp.symbols("cm1 cm2")


def hol_sub(V, plus, minus):
    """express the 4-vector V in terms of its (+a) and (-a) spinor components, then set the (-a) ones to zero"""
    eqs = [sp.Eq(plus[a], sum(SIG[mu][0, a] * V[mu] for mu in range(4))) for a in range(2)] + \
          [sp.Eq(minus[a], sum(SIG[mu][1, a] * V[mu] for mu in range(4))) for a in range(2)]
    sol = sp.solve(eqs, V, dict=True)[0]
    return {v: sol[v].subs({minus[0]: 0, minus[1]: 0}) for v in V}


SUB = {**hol_sub(B, bp, bm), **hol_sub(C, cp, cm)}
LETTER_FIELDS = {"c": "c", "b": "lambda_-^ddagger", "g": "bar_phi", "be": "psi_+"}
# Output normalization: the pi-projection gives coefficients of the iota-columns.  For c, f, phibar these are the
# letters themselves; the beta column is (psi_+ + i sqrt2 Fbar^dd)/3 = Psi/3, so each Psi in an output divides by 3.
OUT_NORM = {"c": 1, "b": 1, "g": 1, "be": sp.Rational(1, 3)}
FIELD_LETTER = {v: k for k, v in LETTER_FIELDS.items()}
PAT = re.compile(r"(.+)\((p1|p2)\)")


def parse(entry):
    word = {}
    other = False
    for f in entry["fields"]:
        if f == "eta":
            continue
        m = PAT.fullmatch(f)
        name, mode = m.group(1), m.group(2)
        if name not in FIELD_LETTER:
            other = True
        word[mode] = name
    coef = sp.sympify(entry["coefficient"], locals={"I": sp.I})
    return word, other, coef


def hol_class(entries):
    """dict (letter at p1, letter at p2) -> polynomial in bp, cp; and the count of dropped (form) monomials"""
    out, dropped = {}, 0
    for e in entries:
        word, other, coef = parse(e)
        if other or len(word) != 2:
            dropped += 1
            continue
        key = (FIELD_LETTER[word["p1"]], FIELD_LETTER[word["p2"]])
        val = sp.expand(coef.subs(SUB, simultaneous=True) * OUT_NORM[key[0]] * OUT_NORM[key[1]])
        if val != 0:
            out[key] = sp.expand(out.get(key, 0) + val)
    return {k: v for k, v in out.items() if v != 0}, dropped


def summary(path):
    res = json.load(open(path))
    s = {"pair": res["pair"], "seconds": res["seconds"]}
    cls = {}
    for key, r in res["gauges"].items():
        rat, dr = hol_class(r["class"]["rational"])
        log, dl = hol_class(r["class"]["log(3/2)"])
        cls[key] = rat
        s[key] = {"class (holomorphic legs)": {f"{a} {b}": str(sp.factor(v)) for (a, b), v in rat.items()},
                  "class log(3/2) (must be empty)": {f"{a} {b}": str(v) for (a, b), v in log.items()},
                  "raw counts [rational, log(3/2), 1/eps]": [len(r["raw"]["rational"]), len(r["raw"]["log(3/2)"]), len(r["raw"]["1/eps"])],
                  "per marked edge class": {m: {f"{a} {b}": str(sp.factor(v)) for (a, b), v in hol_class(pm["rational"])[0].items()}
                                            for m, pm in r["class_per_marked_edge"].items()}}
    if "G0" in cls and "GS" in cls:
        keys = set(cls["G0"]) | set(cls["GS"])
        s["class G0 == GS"] = all(sp.expand(cls["G0"].get(k, 0) - cls["GS"].get(k, 0)) == 0 for k in keys)
    return s


if __name__ == "__main__":
    for p in sys.argv[1:]:
        print(json.dumps(summary(p), indent=1))
