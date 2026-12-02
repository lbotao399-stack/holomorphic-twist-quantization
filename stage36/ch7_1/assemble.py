#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- collect the two-loop scans (scan_marked.py) and the one-loop checks into out/summary.json.

Two-loop rows (three-letter words, projected outputs):
  S  : numerator of s_{2,t} on the holomorphic plane, path parameter symbolic -> t-independent?  (gauge independence
       of the 3 -> 2 class along both segments)
  Pp, R : numerators of u_{2,t} with loop momenta = plane part + delta * antiholomorphic part (delta symbolic):
       zero? exactly linear in delta? (the eps^0 limit of a marked graph keeps the single (q_+, q_-) pairing, i.e.
       the delta^1 coefficient; delta^0 terms give O(eps), delta^2 terms give poles)
"""
import json, glob, re
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
T, Q0 = sp.Symbol("unused"), sp.Symbol("q0")


def load(pattern):
    rows = []
    for f in sorted(glob.glob(str(OUT / pattern))):
        for line in open(f):
            r = json.loads(line)
            r["file"] = Path(f).name
            rows.append(r)
    return rows


def analyse_S(rows):
    out = {"rows": 0, "t-independent": 0, "t-dependent": [], "nonzero rows": 0}
    for r in rows:
        if r["kind"] != "S":
            continue
        out["rows"] += 1
        vals = [sp.sympify(v, locals={"unused": T}) for v in r["class"].values()]
        if vals:
            out["nonzero rows"] += 1
        if all(not sp.expand(v).has(T) for v in vals):
            out["t-independent"] += 1
        else:
            out["t-dependent"].append([r["diagram"], r["word"], r["seg"], r["cut"]])
    return out


def analyse_marked(rows):
    out = {"rows": 0, "zero": 0, "nonzero": [], "nonzero exactly linear in delta": 0}
    for r in rows:
        if r["kind"] not in ("Pp", "R"):
            continue
        out["rows"] += 1
        if not r["class"]:
            out["zero"] += 1
            continue
        lin = True
        for v in r["class"].values():
            e = sp.expand(sp.sympify(v, locals={"q0": Q0}))
            if sp.Poly(e, Q0).monoms() != [(1,)]:
                lin = False
        out["nonzero"].append({"diagram": r["diagram"], "word": r["word"], "seg": r["seg"], "kind": r["kind"],
                               "cut": r["cut"], "marked": r["marked"], "outputs": sorted(r["class"]),
                               "exactly linear in delta": lin, "value at the sample point": r["class"]})
        out["nonzero exactly linear in delta"] += int(lin)
    return out


def main():
    summ = {}
    summ["S along segment 1 (plane, t symbolic)"] = analyse_S(load("scan_Sseg1_*.jsonl"))
    summ["S along segment 2 (plane, t' symbolic)"] = analyse_S(load("scan_Sseg2_*.jsonl"))
    summ["u_2 marked graphs, segment 1 (planeD, t = 3/11)"] = analyse_marked(load("scan_d0bbb_*seg1_planeD.jsonl") +
                                                                             load("scan_d12bbb_*seg1_planeD.jsonl"))
    summ["u_2 marked graphs, segment 2 (planeD, t' = 3/11)"] = analyse_marked(load("scan_seg2bbb_*.jsonl"))
    summ["u_2 marked graphs, segment 1, generic 4D point (fan, t = 3/11, pointwise)"] = analyse_marked(
        load("scan_test2_*.jsonl"))
    for f in ("marked_lines.json", "k2_test.json", "u1_logcheck.json"):
        p = OUT / f
        if p.exists():
            summ[f] = json.loads(p.read_text())
    (OUT / "summary.json").write_text(json.dumps(summ, indent=1, default=str))
    for k, v in summ.items():
        if isinstance(v, dict) and "rows" in v:
            print(k, {kk: (vv if not isinstance(vv, list) else len(vv)) for kk, vv in v.items()})


if __name__ == "__main__":
    main()
