#!/usr/bin/env python3
"""Stage 36 / Ch6-2: Markdown tables from out/ch62_analysis.json and the op/s0ct outputs (spinor components).
Writes out/ch62_tables.md."""
from pathlib import Path
import json
import sympy as sp
import spinor_form as SF

HERE = Path(__file__).resolve().parent
A = json.load(open(HERE / "out" / "ch62_analysis.json"))
NAME = {"g": "phibar", "be": "psihat", "c": "c", "b": "fhat"}


def label(p):
    X, dX, Y, dY = p
    f = lambda L, d: ("".join(f"D{a}" for a in d) + " " if d else "") + NAME[L]
    return f"({f(X, dX)}, {f(Y, dY)})"


lines = ["| pair (D_a = d_{+a}) | max 1/eps^k per cut line | 1/eps^k of the cut sum | A_O (log) | A_P | s1(A_1) | (L) | (D) | (D2) | class G0 = GS | transport U | simplex (att1, att2) |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
details = []
for r in A:
    c = r["checks"]
    kmax = r["max power of 1/eps in a cut graph"]
    per = []
    tot = []
    for k in range(1, kmax + 1):
        per.append(f"1/eps^{k}: " + ", ".join(f"{kk} ({n})" for kk, n in r[f"cut graphs 1/eps^{k}: per line (before summing)"].items()))
        tot.append(f"1/eps^{k}: {len(r[f'cut graphs 1/eps^{k}: total'])} terms")
    simp = [c.get(f"(S) att{i}: class(GS) = i^n <f>_R1 class(GS, (0,0))") for i in (1, 2)]
    lines.append("| " + " | ".join([
        label(r["pair"]), "; ".join(per) or "none", "; ".join(tot) or "none",
        ", ".join(sorted({x.replace("(p1)", "").replace("(p2)", "") for x in r["A_O fields"]})) or "0",
        ", ".join(sorted({x.replace("(p1)", "").replace("(p2)", "") for x in r.get("A_P fields", [])})) or "0",
        ", ".join(r["s^(1)(A_1) fields"]) or "0",
        str(c.get("(L) M A_O + s1(A_1) - {A_S,O} = A_P")), str(c.get("(D) -M B_O - s1(B_1) + {B_S,O} - div1(cut) + B_P = 0")),
        str(c.get("(D2) -M B2_O - s1(B2_1) - div2(cut) + B2_P = 0")), str(c.get("(C) class(G0) = class(GS)")),
        str(all(v for k, v in c.items() if k.startswith("(T)"))), str(simp)]) + " |")
    details.append(f"\n### {label(r['pair'])}\n")
    details.append("A_O (coefficient of log(eps) in O^CT, units 1/16pi^2, gl(2) E01 at p1 = b, E10 at p2 = c; bp_a = b_{+a}):\n")
    for k, v in SF.spinor_terms(r["A_O"]).items():
        details.append(f"- `{k}`: `{v}`")
    if r.get("A_P"):
        details.append("\nA_P (coefficient of log(eps) in (s_0 O)^CT):\n")
        for k, v in SF.spinor_terms(r["A_P"]).items():
            details.append(f"- `{k}`: `{v}`")
    for k in range(1, kmax + 1):
        details.append(f"\nCut graphs, total coefficient of 1/eps^{k}:\n")
        tt = SF.spinor_terms(r[f"cut graphs 1/eps^{k}: total"])
        details.append("\n".join(f"- `{a}`: `{b}`" for a, b in tt.items()) or "- 0")
    details.append("\nClass of s_1 O (G0 = GS), holomorphic legs: " + json.dumps(r["class s_1 O (G0), holomorphic legs"]))
    if "(S) att1 simplex factor i^n <f>" in r:
        details.append("\nSimplex factors i^n <f>_R1: att1 " + r["(S) att1 simplex factor i^n <f>"] + ", att2 " + r["(S) att2 simplex factor i^n <f>"])
(HERE / "out" / "ch62_tables.md").write_text("\n".join(lines) + "\n" + "\n".join(details) + "\n")
print("\n".join(lines))
