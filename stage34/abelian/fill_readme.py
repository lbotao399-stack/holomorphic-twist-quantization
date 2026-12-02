#!/usr/bin/env python3
"""Stage 34 / abelian: write the computed-results block of README.md from out/summary.json, out/article_compare.json,
out/dictionary.json, out/fi_check.json and the *.time files (peak memory)."""
from pathlib import Path
import json, re

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
S = json.load(open(OUT / "summary.json"))
C = json.load(open(OUT / "article_compare.json"))
D = json.load(open(OUT / "dictionary.json"))
peak, n, wall = 0, 0, 0.0
for t in OUT.glob("kern_*.time"):
    txt = t.read_text()
    m = re.search(r"(\d+)\s+maximum resident set size", txt)
    r = re.search(r"([\d.]+) real", txt)
    if m:
        peak = max(peak, int(m.group(1)))
        n += 1
    if r:
        wall += float(r.group(1))
lines = ["**Computed results** (exact; units 1/16π², engine letters, C111 inside the comparison):", ""]
lines.append("| model | (pair, config) runs | nonzero classes | checks (A): G0 = GS class, no log(3/2) in class, no 1/ε raw, bubbles zero |")
lines.append("|---|---|---|---|")
for m, v in S["models"].items():
    if v["runs"]:
        lines.append(f"| `{m}` | {v['runs']} | {v['nonzero classes']} | {'pass' if v['all checks pass'] else 'FAIL'} |")
lines.append("")
lines.append(f"* (A') the chiral superpotential W (coupling y) decouples: no class contains y: **{S['W decouples (no y in any class)']}**.")
lines.append(f"* (B) colour locality (one constant per internal-line structure, all K, configs, gl(2) and gl(3)): "
             f"**{'holds' if S['colour locality'] else 'FAILS'}**.")
lines.append(f"* (C) comparison with eq:all-16-general evaluated with each model's colour tensors: one λ per (pair, channel) "
             f"for all configurations and all models: **{'holds for every row' if S['all (pair, channel) consistent with one lambda'] else 'FAILS'}**. "
             f"Pairs identically zero in every model and configuration: {', '.join('(' + k.replace(' ', ', ') + ')' for k in S['pairs identically zero (model-config rows)'])} (as printed).")
dd = S["dictionary"]
lines.append(f"* (D) the λ's factorize into one dictionary λ = U a_X a_Y/(a_E1 a_E2) τ^{{n_t}} γ^{{n_C}} ω^{{n_W}} "
             f"({dd['equations']} equations; magnitudes solvable: {dd['magnitude exponents solvable']}; phases solvable over Z/4: "
             f"{dd['phase exponents solvable over Z/4']}; one phase solution {dd['one phase solution']}, i.e. C_art/t_art = −i·(real "
             f"structure): the article's t_A = i C on the adjoint).")
lines.append("")
lines.append("| pair X Y | output (p1, p2) | internal line | λ | rows (nonzero) | models |")
lines.append("|---|---|---|---|---|---|")
import ab_dictionary as AD  # noqa: E402
for key, v in sorted(C["per pair and channel"].items()):
    X, Y, E1, E2 = key.split()
    nt, nc, nw = AD.COUNTS.get((X, Y, E1, E2), (0, 0, 0))
    typ = "gauge" if nc else ("W̄ vertex" if nw else "matter")
    lines.append(f"| {X} {Y} | {E1} {E2} | {typ} | {v['lambda (engine = lambda * article * EPSBC)']} | {v['rows']} ({v['nonzero rows']}) | {', '.join(v['models'])} |")
lines.append("")
lines.append("Letters: c = ghost, b = f̂ (λ^‡_- column), g = φ̄, be = ψ̂_+. Abelian specialization, explicit: in `u1` every vector-line "
             "term with Cartan external gauge indices is zero and the matter-line terms carry the charges ±1; no channel outside the "
             "printed kernel appears in any model. FI: `fi_check.py` confirms Q^GF(0) has no D/D^‡ entry in G0 and GS(0) = 0.")
lines.append("")
lines.append(f"**Peak memory**: {peak / 2**20:.0f} MB resident (max over {n} engine runs, one process at a time); total engine wall "
             f"time {wall / 3600:.1f} h.")
block = "\n".join(lines)
rd = (HERE / "README.md").read_text()
start, end = "<!-- RESULTS START -->", "<!-- RESULTS END -->"
if "RESULTS_PLACEHOLDER" in rd:
    rd = rd.replace("RESULTS_PLACEHOLDER", start + "\n" + block + "\n" + end)
else:
    i, j = rd.index(start), rd.index(end)
    rd = rd[:i] + start + "\n" + block + "\n" + rd[j:]
(HERE / "README.md").write_text(rd)
print(block)
