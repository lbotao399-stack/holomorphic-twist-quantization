#!/usr/bin/env python3
"""Stage 31, two loops: assemble the 3 -> 2 part of s_2 in G0 (and GS) and compare with stage24/q2_fan.json and
stage26/twoloop.

Per word and output pair (E, E'), in units (N/16pi^2)^2 per face with eps(b,c)^2 factored out, the raw two-loop sum
is R = sum_diagrams sum_cuts sign_d I_{d,c}, and the s_2 coefficient is [Q_2] = (-1)^odd R (odd source eta, as in
stage24/q2_fan_analyze.py); Stage 24 states 24 [Q_2] = C_s.

Sources:
  fan (diagram 0): scan_d0.json at the generic holomorphic point gives W_c / N_c = C for every cut and both gauges
     (checked here); sym_d0.json (exact polynomials, cuts L0, L1) and int_d0.json confirm N = C N_c and the
     integrals; I_c are the exact per-cut values (fan_ref.py, PSLQ, sum 1/24 to 1e-13);
  bubble diagrams (1, 2): sym_d1/2.json exact numerators; n(t) = U^4 N(saddle) is computed here;
  quartic diagrams (3-6) and the remaining cuts of 1, 2: zero at the generic holomorphic point (scan_d*.json).
Writes results.json.
"""
from pathlib import Path
import json, math
import sympy as sp
import integrate_diag as ID

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
ROOT = HERE.parents[1]
g, ybar = ID.g, ID.ybar
LOC = ID.LOC
L2, L3 = sp.log(2), sp.log(3)
FAN_EXACT = {"k0": (27 * L3 - 41 * L2 - 1) / 72, "k1": (24 * L3 - 36 * L2 - 1) / 72, "k2": (27 * L3 - 41 * L2 - 1) / 72,
             "r1": (3 + 59 * L2 - 39 * L3) / 72, "r2": (3 + 59 * L2 - 39 * L3) / 72}
FAN_MAP = {"L0": "k0", "L1": "k1", "L2": "k2", "L3": "r1", "L4": "r2"}
WORDS = ["b b b", "c b b", "g b be", "g g b", "c g be"]
NAMES = {0: "fan", 1: "bubble A (X1 X2 on one cubic vertex)", 2: "bubble B (X0 X1 on one cubic vertex)",
         3: "quartic, X1 X2 on w", 4: "quartic, X0 X1 on w", 5: "quartic, X0 X1 on a, E E' on w",
         6: "quartic, X1 X2 on a, E E' on w"}


def fan_Nc_at_scan_point():
    (q0, q1), (q2, q3) = (sp.Rational(3, 7), sp.Rational(-2, 5)), (sp.Rational(5, 11), sp.Rational(1, 3))
    e = lambda u, v: u[0] * v[1] - u[1] * v[0]
    k0, k1 = (q0, q1), (q2, q3)
    r1 = (q0 - 1, q1)
    r2 = (r1[0] + k1[0], r1[1] + k1[1])
    k2 = (-r2[0], 1 - r2[1])
    k = {0: k0, 1: k1, 2: k2}
    r = {0: (-1, 0), 1: r1, 2: r2}
    out = {}
    for cut in FAN_EXACT:
        kind, m = cut[0], int(cut[1])
        skip = {m} if kind == "k" else {m - 1, m}
        val = sp.Integer(1)
        for j in range(3):
            if j not in skip:
                val *= e(k[j], r[j])
        if kind == "r":
            val *= e(k[m - 1], k[m])
        out[cut] = sp.Rational(val)
    return out


def main():
    q2 = json.load(open(ROOT / "stage24" / "q2_fan.json"))["rows"]
    scan = {i: json.load(open(OUT / f"scan_d{i}.json")) for i in range(7)}
    sym = {i: json.load(open(OUT / f"sym_d{i}.json")) for i in (0, 1, 2) if (OUT / f"sym_d{i}.json").exists()}
    Nc = fan_Nc_at_scan_point()
    res = {"units": "(N/16pi^2)^2 per face, eps(b,c)^2 factored; R raw, [Q_2] = (-1)^odd R; table entries 24 [Q_2]",
           "checks": {}, "words": {}, "bubble diagrams: n(t) = U^4 N(saddle)": {}}
    # fan constant
    fanC, ok_fan = {}, True
    for word in WORDS:
        Cs = {}
        for key in ("G0", "GS"):
            for lab, e in FAN_MAP.items():
                row = scan[0]["rows"][f"{word} | {key} | cut {lab}"]["class / eps(b,c)^2 (s=1)"]
                for pair, v in row.items():
                    Cs.setdefault(pair, set()).add(sp.expand(sp.sympify(v, locals=LOC) / Nc[e]))
        ok_fan &= all(len(s) == 1 for s in Cs.values())
        fanC[word] = {p: list(s)[0] for p, s in Cs.items()}
    res["checks"]["fan: W_c/N_c = one constant C (5 cuts, G0 and GS) at the holomorphic scan point"] = ok_fan
    res["checks"]["fan per-cut integrals sum to 1/24 exactly"] = sp.simplify(sum(FAN_EXACT.values()) - sp.Rational(1, 24)) == 0
    # exact fan numerators equal C N_c (cuts computed symbolically)
    q = sp.symbols("q0:4")
    ok_sym = True
    if 0 in sym:
        lines, route, T, U, KL = ID.setup(sym[0])
        for tag, row in sym[0]["rows"].items():
            word, key, cut = [s.strip() for s in tag.split("|")]
            lab = cut.replace("cut ", "")
            for pair, s in row["N / eps(b,c)^2"].items():
                N = sp.sympify(s, locals=LOC)
                # N_c as a polynomial: k = (q0, q1), l = (q2, q3), p1 = (1,0), p2 = (0,1)
                e = lambda u, v: u[0] * v[1] - u[1] * v[0]
                k0, k1 = (q[0], q[1]), (q[2], q[3])
                r1 = (q[0] - 1, q[1]); r2 = (r1[0] + k1[0], r1[1] + k1[1]); k2 = (-r2[0], 1 - r2[1])
                kk = {0: k0, 1: k1, 2: k2}; rr = {0: (-1, 0), 1: r1, 2: r2}
                kind, m = FAN_MAP[lab][0], int(FAN_MAP[lab][1])
                skip = {m} if kind == "k" else {m - 1, m}
                Ncs = sp.Integer(1)
                for j in range(3):
                    if j not in skip:
                        Ncs *= e(kk[j], rr[j])
                if kind == "r":
                    Ncs *= e(kk[m - 1], kk[m])
                ok_sym &= sp.expand(N - fanC[word][pair] * Ncs) == 0
    res["checks"]["fan: exact G0 numerator = C N_c as polynomials (cuts in sym_d0.json)"] = ok_sym
    # bubble diagrams
    zero_bubble = {}
    for i in (1, 2):
        if i not in sym:
            continue
        lines, route, T, U, KL = ID.setup(sym[i])
        for tag, row in sym[i]["rows"].items():
            for pair, s in row["N / eps(b,c)^2"].items():
                N = sp.sympify(s, locals=LOC)
                n = sum((ID.n_of_t(Nij, U, KL) * g ** a * ybar ** b_ for (a, b_), Nij in ID.split_couplings(N).items()), 0)
                n = sp.expand(n)
                res["bubble diagrams: n(t) = U^4 N(saddle)"][f"d{i} | {tag} | {pair}"] = {
                    "N factored": str(sp.factor(N)), "n(t)": str(n)}
                zero_bubble[(i, tag, pair)] = (n == 0)
    # exact G0 == GS for the bubble rows computed in both gauges
    same = []
    for i in (1, 2):
        if i not in sym:
            continue
        for tag, row in sym[i]["rows"].items():
            if "| GS |" not in tag:
                continue
            other = sym[i]["rows"].get(tag.replace("| GS |", "| G0 |"))
            if other is None:
                continue
            a, b = row["N / eps(b,c)^2"], other["N / eps(b,c)^2"]
            same.append(set(a) == set(b) and all(sp.expand(sp.sympify(a[p], locals=LOC) - sp.sympify(b[p], locals=LOC)) == 0 for p in a))
    res["checks"]["bubble rows: exact G0 numerator == exact GS numerator (rows computed in both)"] = (all(same), len(same)) if same else None
    res["checks"]["bubble diagrams: n(t) == 0 identically for every computed row"] = all(zero_bubble.values()) if zero_bubble else None
    # totals
    for word in WORDS:
        entry = {"Stage 24 C_s = 24 [Q_2]": q2[word]["C_s (graph)"], "per diagram 24 [Q_2] contribution (G0)": {},
                 "pointwise non-zero cuts (G0)": {}}
        total = {}
        odd = None
        for i in range(7):
            per, nz = {}, []
            for tag, row in scan[i]["rows"].items():
                w, key, cut = [s.strip() for s in tag.split("|")]
                if w != word or key != "G0":
                    continue
                odd = row["odd"]
                lab = cut.replace("cut ", "")
                cls = row["class / eps(b,c)^2 (s=1)"]
                if not cls:
                    continue
                nz.append(lab)
                for pair in cls:
                    if i == 0:
                        v = fanC[word][pair] * FAN_EXACT[FAN_MAP[lab]]
                    else:
                        z = zero_bubble.get((i, f"{word} | G0 | cut {lab}", pair))
                        v = 0 if z else sp.nan
                    per[pair] = per.get(pair, 0) + v
            sgn = -1 if odd else 1
            entry["pointwise non-zero cuts (G0)"][f"{i} {NAMES[i]}"] = nz
            entry["per diagram 24 [Q_2] contribution (G0)"][f"{i} {NAMES[i]}"] = {p: str(sp.simplify(24 * sgn * v)) for p, v in per.items()}
            for p, v in per.items():
                total[p] = total.get(p, 0) + v
        sgn = -1 if odd else 1
        tot = {p: sp.simplify(24 * sgn * v) for p, v in total.items()}
        tot = {p: v for p, v in tot.items() if v != 0}
        ref = {p: sp.sympify(v, locals=LOC) for p, v in q2[word]["C_s (graph)"].items()}
        entry["odd source"] = odd
        entry["G0 total 24 [Q_2]"] = {p: str(v) for p, v in tot.items()}
        entry["G0 total == Stage 24"] = set(tot) == set(ref) and all(sp.expand(tot[p] - ref[p]) == 0 for p in tot)
        res["words"][word] = entry
    res["checks"]["tr(fff): c(p1) f(p2) coefficient = +g^3/24, f(p1) c(p2) = -g^3/24 (stage26 DR)"] = (
        res["words"]["b b b"]["G0 total 24 [Q_2]"].get("c b") == "g**3" and res["words"]["b b b"]["G0 total 24 [Q_2]"].get("b c") == "-g**3")
    json.dump(res, open(HERE / "results.json", "w"), indent=1)
    for k, v in res["checks"].items():
        print(k, ":", v)
    for w, e in res["words"].items():
        print(w, "G0 total", e["G0 total 24 [Q_2]"], " Stage 24", e["Stage 24 C_s = 24 [Q_2]"], " equal:", e["G0 total == Stage 24"])


if __name__ == "__main__":
    main()
