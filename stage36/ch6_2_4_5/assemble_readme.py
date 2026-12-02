#!/usr/bin/env python3
"""Stage 36: fill the README placeholders from the JSON outputs (re-runnable)."""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
SP = Path("/private/tmp/claude-501/-Users-libotao-Library-Application-Support-Claude-scratch-workspaces-b455e9ee-2098-42da-b2e5-419a9148f793-f85d7e7c-ef8c-4060-b9d7-169cc1e3eef0-scratch-2026-11-19-4c52b7/8080446f-e0c1-43d4-80bc-83e0fecafec0/scratchpad")
NAME = {"g": "φ̄", "be": "ψ̂₊", "c": "c", "b": "f̂"}
A = json.load(open(HERE / "out" / "ch62_analysis.json"))
order = ["g_be1", "g1_be", "g1_be2", "c_b1", "c1_b", "c1_b2", "g_b1", "g1_b", "g1_b2", "g_be", "c_b", "g_b"]
rows = []
def lab(p):
    X, dX, Y, dY = p
    f = lambda L, d: "".join(f"D{a}" for a in d) + NAME[L]
    return f"({f(X, dX)}, {f(Y, dY)})"
byt = {"".join([r["pair"][0], r["pair"][1], "_", r["pair"][2], r["pair"][3]]): r for r in A}
for t in order:
    r = byt.get(t)
    if r is None:
        continue
    c = r["checks"]
    fmt = lambda x: "✓" if x is True else ("✗" if x is False else "—")
    short = lambda fl: ", ".join(sorted({x.replace("(p1)", "").replace("(p2)", "").replace("bar_lambda_dot+", "λ̄₁").replace("bar_lambda_dot-", "λ̄₂").replace("bar_phi", "φ̄").replace("V0", "V").replace("V1", "V").replace("V2", "V").replace("V3", "V").replace(" ", "") for x in fl})) or "0"
    T = all(v for k, v in c.items() if k.startswith("(T)"))
    S = [c.get(f"(S) att{i}: class(GS) = i^n <f>_R1 class(GS, (0,0))") for i in (1, 2)]
    rows.append("| " + " | ".join([lab(r["pair"]), "none" if r["max power of 1/eps in a cut graph"] == 0 else str(r["max power of 1/eps in a cut graph"]),
        short(r["A_O fields"]), short(r.get("A_P fields") or []) if r.get("A_P fields") is not None else "—",
        fmt(c.get("(L) M A_O + s1(A_1) - {A_S,O} = A_P")), fmt(c.get("(D) -M B_O - s1(B_1) + {B_S,O} - div1(cut) + B_P = 0")),
        fmt(c.get("(D2) -M B2_O - s1(B2_1) - div2(cut) + B2_P = 0")), fmt(c.get("(K) {F_1, O} = 0")),
        fmt(c.get("(C) class(G0) = class(GS)")), fmt(T), ", ".join(fmt(x) for x in S)]) + " |")
s62 = open(SP / "ch62_section.md").read().replace("CH62_ROWS", "\n".join(rows))
s64 = open(SP / "ch64_section.md").read() if (SP / "ch64_section.md").exists() else "CH64 pending"
s65 = open(SP / "ch65_section.md").read()
# Ch6-5 polygon numbers
p = HERE / "out" / "ch65_polygons.json"
if p.exists():
    C = json.load(open(p))
    txt = "; ".join(f"{m}: {d['colour assignments with all vertices nonzero']} colour assignments with all vertices nonzero, "
                    f"{d['nonzero (K, P_ac, ..., P_ac) contractions']} nonzero (K_L, P_ac, …, P_ac) contractions"
                    + (f", first contact contraction P_ac(v₁v₂) nonzero in {d['nonzero first contact contraction P_ac(v1 v2) (control: contact lines exist)']}" if m != "m = 2" else "")
                    for m, d in C.items() if m.startswith('m ='))
    full = HERE / "out" / "ch65_pac_cycles.json"
    agree = json.load(open(full))["End sets agree (article vs engine, V^dd components merged)"] if full.exists() else "see log"
    s65 = s65.replace("CH65_POLY", txt + f". End sets, article vs engine: agree = {agree}.")
s65 = s65.replace("CH65_POLY", "pending")
pg = HERE / "out" / "pg_summary.md"
s62 = s62.replace("PG_LINE", open(pg).read().strip() if pg.exists() else "see `out/pg_*.json` (pending).")
kw = HERE / "out" / "konishi_W_summary.md"
s62 = s62.replace("KONISHI_W_LINE", open(kw).read().strip() if kw.exists() else "")
R = open(HERE / "out" / "README_template.md").read()
R = R.replace("RESULTS_CH62", s62).replace("RESULTS_CH64", s64).replace("RESULTS_CH65", s65)
ch64line = open(SP / "ch64_line.txt").read().strip() if (SP / "ch64_line.txt").exists() else "pending"
R = R.replace("CH64_LINE", ch64line)
(HERE / "README.md").write_text(R)
print("README assembled")
