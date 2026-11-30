#!/usr/bin/env python3
"""Stage 31, two loops: superpotential words (W-bar vertex, coupling ybar) in G0, from out/scan_ybar_d*.json.

Per word and output pair, at the generic holomorphic point:
  fan:      W_c / N_c = C (one constant for the 5 cuts and both gauges, ybar parts included);
  bubbles:  W_c / B_c = C with the SAME constant, where B_c is the universal bubble polynomial of the cut at the point,
            B_c = W_c(tr fff -> c f) / C(tr fff -> c f) (scan_d1/2.json); B_c vanishes identically at the Kirchhoff
            saddle (exact polynomials, sym_d1/2.json), so the bubble graphs integrate to 0;
  quartic:  zero for every cut and gauge;
  total:    24 [Q_2] = (-1)^odd C  vs  stage24/q2_fan.json  C_s.
Writes results_ybar.json.
"""
from pathlib import Path
import json
import sympy as sp
import assemble as A

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
LOC = A.LOC
WORDS = ["b b be", "b be be", "be be be", "g be be"]


def main():
    q2 = json.load(open(A.ROOT / "stage24" / "q2_fan.json"))["rows"]
    sc = {i: json.load(open(OUT / f"scan_ybar_d{i}.json")) for i in range(7)}
    base = {i: json.load(open(OUT / f"scan_d{i}.json")) for i in (1, 2)}
    Nc = A.fan_Nc_at_scan_point()
    Cbbb = sp.Symbol("g") ** 3                      # raw C(tr fff -> c f)
    res = {"words": {}}
    allok = True
    for word in WORDS:
        e = {"Stage 24 C_s": q2[word]["C_s (graph)"]}
        # fan constant
        Cs, odd = {}, None
        for key in ("G0", "GS"):
            for lab, ed in A.FAN_MAP.items():
                row = sc[0]["rows"][f"{word} | {key} | cut {lab}"]
                odd = row["odd"]
                for pair, v in row["class / eps(b,c)^2 (s=1)"].items():
                    Cs.setdefault(pair, set()).add(sp.expand(sp.sympify(v, locals=LOC) / Nc[ed]))
        fan_ok = all(len(s) == 1 for s in Cs.values())
        C = {p: list(s)[0] for p, s in Cs.items()}
        e["fan: one constant (5 cuts x 2 gauges)"] = fan_ok
        e["fan C (raw)"] = {p: str(v) for p, v in C.items()}
        # bubbles
        bub_ok, bub_rows = True, {}
        for i in (1, 2):
            for key in ("G0", "GS"):
                for tag, row in sc[i]["rows"].items():
                    w, k, cut = [s.strip() for s in tag.split("|")]
                    if w != word or k != key:
                        continue
                    cls = row["class / eps(b,c)^2 (s=1)"]
                    if not cls:
                        continue
                    Bref = base[i]["rows"][f"b b b | G0 | {cut}"]["class / eps(b,c)^2 (s=1)"].get("c b")
                    Bc = sp.expand(sp.sympify(Bref, locals=LOC) / Cbbb)
                    for pair, v in cls.items():
                        ratio = sp.expand(sp.sympify(v, locals=LOC) / Bc)
                        ok = sp.expand(ratio - C.get(pair, 0)) == 0
                        bub_ok &= ok
                        bub_rows[f"d{i} {key} {cut} {pair}"] = {"W/B_c": str(ratio), "= fan C": ok}
        e["bubbles: W_c = C B_c (same C as the fan)"] = bub_ok
        e["bubble rows"] = bub_rows
        quart = all(not r["class / eps(b,c)^2 (s=1)"] for i in (3, 4, 5, 6) for t, r in sc[i]["rows"].items() if t.startswith(word + " |"))
        e["quartic diagrams zero (all cuts, both gauges)"] = quart
        sgn = -1 if odd else 1
        tot = {p: sp.expand(sgn * v) for p, v in C.items() if v != 0}
        ref = {p: sp.sympify(v, locals=LOC) for p, v in q2[word]["C_s (graph)"].items()}
        e["G0 total 24 [Q_2] (fan; bubbles and quartic integrate to 0)"] = {p: str(v) for p, v in tot.items()}
        e["equal to Stage 24"] = set(tot) == set(ref) and all(sp.expand(tot[p] - ref[p]) == 0 for p in tot)
        allok &= fan_ok and bub_ok and quart and e["equal to Stage 24"]
        res["words"][word] = e
        print(word, "fan", fan_ok, "bubbles", bub_ok, "quartic", quart, "total", e["G0 total 24 [Q_2] (fan; bubbles and quartic integrate to 0)"], "Stage24", ref, e["equal to Stage 24"])
    res["all ok"] = allok
    json.dump(res, open(HERE / "results_ybar.json", "w"), indent=1)
    print("ALL OK", allok)


if __name__ == "__main__":
    main()
