#!/usr/bin/env python3
"""Stage 24: read fan_paths.py outputs.

Linear letters: for every marked edge and both passes, W_c/N_c on projected holomorphic legs contains no weight
(only H lines contribute, pointwise in the loop momenta, at every t and t'), and equals the split-gauge constant
of q2_fan.py (stage24/out/q2fan_<word>.json, raw coefficient of eta).
Quadratic part of f on the last letter: pass A (t in [1,2], t') is zero; every term of pass X (t in [0,1]) carries
a weight X_e (so it vanishes at t = 1) and an external gauge field.
Writes stage24/fan_paths.json
"""
from pathlib import Path
import json
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "stage24" / "out"
LOC = {"I": sp.I, "g": sp.Symbol("g"), "ybar": sp.Symbol("ybar"), "y": sp.Symbol("y")}


def weights(expr):
    return sorted(str(s) for s in expr.free_symbols if str(s).split("_")[0] in ("X", "A0", "Ah"))


def main():
    res = {"linear letters": {}, "quadratic part of f": {}}
    ok_lin, ok_q = True, True
    for p in sorted(OUT.glob("fanpaths_n*.json")):
        r = json.load(open(p))
        w = r["word"]
        if r["fquad letter"] is None:
            ref = {}
            if r["n"] == 2:
                q2 = json.load(open(OUT / f"q2fan_{w.replace(' ', '_')}.json"))
                ref = {k: sp.sympify(v, locals=LOC) for k, v in q2["per_config"][0]["GS k0"].items()}
            rows, ok_w = {}, True
            for e, rec in r["marked"].items():
                for pas, blk in rec.items():
                    vals = {k: sp.sympify(v, locals=LOC) for k, v in blk["assignments"].items()}
                    nw = all(not weights(v) for v in vals.values())
                    eq = (not ref and r["n"] == 1) or (set(vals) == {k for k, v in ref.items() if v != 0}
                                                      and all(sp.expand(vals[k] - ref[k]) == 0 for k in vals))
                    ok_w &= nw and eq
                    rows[f"{e} {pas[:6]}"] = {"weights appearing": sorted({x for v in vals.values() for x in weights(v)}),
                                              "W/N": {k: str(v) for k, v in vals.items()},
                                              "equal to the split-gauge constant of q2_fan": eq}
            res["linear letters"][f"n={r['n']} {w}"] = {"no weight anywhere, equal to the direct constant": ok_w, "rows": rows}
            ok_lin &= ok_w
            print(f"n={r['n']}", w, "pointwise holomorphic and equal:", ok_w)
        else:
            okA, okX, rowsq = True, True, {}
            for e, rec in r["marked"].items():
                A = rec["pass A (t in [1,2], t' in [0,1])"]["assignments"]
                X = rec["pass X (t in [0,1])"]["assignments"]
                okA &= not A
                for k, v in X.items():
                    ex = sp.expand(sp.sympify(v, locals=LOC))
                    terms = ex.as_ordered_terms()
                    has_x = all(any(str(s).startswith("X_") for s in t_.free_symbols) for t_ in terms)
                    has_v = k.split()[-1].startswith("V")
                    okX &= has_x and has_v
                rowsq[e] = {"pass A": len(A), "pass X terms": len(X),
                            "weights in pass X": sorted({x for v in X.values() for x in weights(sp.sympify(v, locals=LOC))})}
            res["quadratic part of f"][f"{w}, letter {r['fquad letter']}"] = {
                "zero for t in [1,2] and along t'": okA, "pass X: every term has an X weight and an external V": okX, "rows": rowsq}
            ok_q &= okA and okX
            print(w, "f_quad: zero on [1,2] and t':", okA, "| only through X, with external V:", okX)
    res["ALL linear"] = ok_lin
    res["ALL quadratic f"] = ok_q
    json.dump(res, open(ROOT / "stage24" / "fan_paths.json", "w"), indent=1)
    print("ALL linear:", ok_lin, " ALL quadratic f:", ok_q)


if __name__ == "__main__":
    main()
