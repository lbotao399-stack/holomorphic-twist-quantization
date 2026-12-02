#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- the pairing-sign question of audit item Ch6-3.

eq:hol-triangle-simplex writes 32 pi^2 s_1[X(x') Y(x'')] = int_{R1} {d_{+a}(s_0 X)|_{x1}, d_+^a(s_0 Y)|_{x2}}_hol with a
letter pairing {-,-}_hol and a Leibniz rule.  Candidates:
  pairing A (author's live text):  {c^M, fhat_N} = +4 delta = -{fhat_N, c^M},  {psihat^M, phibar_N} = +i sqrt2 delta
                                   = -{phibar_N, psihat^M};
  pairing B (our earlier ch06):     {c^A, fhat_B} = -4 delta,  {phibar_I, psihat^J} = +i sqrt2 delta  (all flipped);
  Leibniz RL: right derivative on the first slot, left derivative on the second (the author's rule);
  Leibniz LR: left derivative on the first slot, right derivative on the second.
For each combination the 16 kernels are built from s_0 of eq:bv-completed-q-action and compared with
  (i) eq:all-16-general as printed, (ii) the class (iota pi x iota pi) Theta_std of the 4D graphs computed from the
  literal Chapter 5 action (out/pairs/*.json is not needed: the graphs are recomputed here).
Writes out/pairing_sign.json.
"""
import sys, json, itertools
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_twosite import *         # noqa
from c135_graphs import TriangleEngine, integrate

PAR = {"c": 1, "phib": 0, "psihat": 1, "fhat": 0}
# s_0 X: list of (coef, tensor, labels, letters) ; labels: tensor slot labels using 'x' for X's own index and
# 'a','b' for the two letters' indices (letters given as (name, label))
S0 = {
    "c": [(Q2(Fr(1, 2)), "C", ["x", "a", "b"], [("c", "a"), ("c", "b")])],
    "phib": [(I_, "t", ["a", "b", "x"], [("c", "a"), ("phib", "b")])],
    "psihat": [(-I_, "t", ["a", "x", "b"], [("c", "a"), ("psihat", "b")]),
               (Q2(0, 0, 0, Fr(-1, 2)), "Wb", ["x", "a", "b"], [("phib", "a"), ("phib", "b")])],
    "fhat": [(ONE, "C", ["b", "x", "a"], [("c", "a"), ("fhat", "b")]),
             (Q2(0, 0, -2), "t", ["x", "a", "b"], [("phib", "a"), ("psihat", "b")])],
}


def pairing(u, v, which):
    """{u, v}_hol for BPS letter names"""
    A = {("c", "fhat"): Q2(4), ("fhat", "c"): Q2(-4), ("psihat", "phib"): IR2, ("phib", "psihat"): -IR2}
    val = A.get((u, v))
    if val is None:
        return None
    return val if which == "A" else -val


def kernel(X, Y, which, leib):
    """1/4 K(X,Y) as a two-site object (coincident points)"""
    out = {}
    for ca, ta, la, La in S0[X]:
        for cb, tb, lb, Lb in S0[Y]:
            for iu, (u, ul) in enumerate(La):
                for iv, (v, vl) in enumerate(Lb):
                    pv = pairing(u, v, which)
                    if pv is None:
                        continue
                    if leib == "RL":
                        s1 = -1 if PAR[u] * sum(PAR[n] for n, _ in La[iu + 1:]) % 2 else 1
                        s2 = -1 if PAR[v] * sum(PAR[n] for n, _ in Lb[:iv]) % 2 else 1
                    else:
                        s1 = -1 if PAR[u] * sum(PAR[n] for n, _ in La[:iu]) % 2 else 1
                        s2 = -1 if PAR[v] * sum(PAR[n] for n, _ in Lb[iv + 1:]) % 2 else 1
                        # left derivative on the first slot pulls u to the left of A, right derivative on the
                        # second slot pushes v to the right of B: the remaining letters keep their order
                    z1 = [n for i, (n, _) in enumerate(La) if i != iu][0]
                    z1l = [l for i, (_, l) in enumerate(La) if i != iu][0]
                    z2 = [n for i, (n, _) in enumerate(Lb) if i != iv][0]
                    z2l = [l for i, (_, l) in enumerate(Lb) if i != iv][0]
                    ren1 = {"x": "x", ul: "k", z1l: "o1"}
                    ren2 = {"x": "y", vl: "k", z2l: "o2"}
                    coef = ca * cb * pv * Q2(s1 * s2) * Q2(Fr(1, 4))
                    out = ts_add(out, term(coef, ta, [ren1[l] for l in la], tb, [ren2[l] for l in lb], z1, z2))
    return out


def main():
    ops = gauge_family_ops(1)
    E = TriangleEngine(QGF_cov(1))
    CD = ColourData("su2_2+2+1")
    res = {}
    for X in BPS:
        for Y in BPS:
            r = E.pair(X, Y)
            Th = {}
            for lab, d in r.items():
                for kk, num in d.items():
                    Th = ts_add(Th, {kk: integrate(num, lab[0])})
            cls = IPIP(Th)
            xk, yk = LETTER_COLOUR[X], LETTER_COLOUR[Y]
            row = {"4D class == printed eq:all-16-general": numeric_equal(cls, khol_quarter(X, Y), CD, xk, yk)[0]}
            for which in ("A", "B"):
                for leib in ("RL", "LR"):
                    K = kernel(X, Y, which, leib)
                    row[f"pairing {which}, Leibniz {leib}: == 4D class"] = numeric_equal(cls, K, CD, xk, yk)[0]
                    row[f"pairing {which}, Leibniz {leib}: == printed"] = numeric_equal(khol_quarter(X, Y), K, CD, xk, yk)[0]
            res[f"{X},{Y}"] = row
            print(X, Y, row, flush=True)
    summary = {}
    for k in next(iter(res.values())):
        summary[k] = all(v[k] for v in res.values())
    res["_all_16"] = summary
    print(json.dumps(summary, indent=1))
    (HERE / "out" / "pairing_sign.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
