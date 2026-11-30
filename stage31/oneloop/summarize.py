#!/usr/bin/env python3
"""Stage 31 one loop: Markdown tables for README.md from out/*.json (run after analysis_ops.py)."""
import json, re, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
sys.path.insert(0, str(ROOT / "stage23"))
import q1_analyze as QA                                    # noqa: E402

PAT = re.compile(r"(.+)\((-?\w+)\)")
NICE = {"c": "c", "b": "f", "g": "phibar", "be": "Psi"}


def fieldset(entries):
    s = set()
    for e in entries:
        names = tuple(sorted(PAT.fullmatch(f).group(1) for f in e["fields"] if f != "eta"))
        s.add(" ".join(names))
    return sorted(s)


def ops_table():
    rows = json.load(open(OUT / "analysis_ops.json"))
    lines = ["| tr(X Y) | theory | log(L/eps) mixing A_O (field content) | (s_0 O)^CT: A_P terms | lock (L') | "
             "cut finite: rational + log(3/2) terms (= -Stage 24) | class of s_1 O on holomorphic legs (units g^2/16pi^2, gl(2)) | M(s_1 O)=0 |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        X, dX, Y, dY = r["pair"]
        op = json.load(open(OUT / f"op_{X}{dX}_{Y}{dY}_{r['theory']}.json"))
        ao = fieldset(op["unmarked_log(L/eps)_A_O"]) or ["0"]
        ap = len(r.get("A_P", [])) if "A_P" in r else "n/a"
        lock = r["checks"].get("(L') full log lock M(A_O) - {A_S,O} = A_P  [(s_0O)^CT = A_P log eps]",
                               r["checks"]["(L) log lock M(A_O) = {A_S,O}"])
        cls, _ = QA.hol_class(r["class"])
        cls_s = "; ".join(f"{NICE[a]}{NICE[b]}: {sp.factor(v)}" for (a, b), v in cls.items()) or "0"
        st24 = r["checks"].get("(C) triangles + bubbles = -(Stage 24 raw) (rational)", "")
        lines.append(f"| tr({NICE[X]}{dX} {NICE[Y]}{dY}) | {r['theory']} | {', '.join(ao)} | {ap} | {lock} | "
                     f"{len(r['s_1 O raw rational'])} + {len(r['s_1 O raw log(3/2)'])} {'(=)' if st24 is True else ''} | "
                     f"{cls_s} | {r['checks']['(Z) M(s_1 O) = 0 (rational)'] and r['checks']['(Z) M(s_1 O) = 0 (log 3/2)']} |")
    return "\n".join(lines)


if __name__ == "__main__":
    print(ops_table())
