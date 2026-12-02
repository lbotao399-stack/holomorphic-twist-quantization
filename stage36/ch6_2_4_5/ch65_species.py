#!/usr/bin/env python3
"""Stage 36 / Ch6-5: species list of the engine's cubic monomials (field content, colour-independent), with the
letters of supp P_ac,0 marked; used to cross-check the vertex list written in the proof of lem:contact-matching."""
from pathlib import Path
import itertools, json, sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "stage31" / "oneloop"))
import ol_engine as E
MC = E.MC; NP = MC.NP; NAMES = MC.NAMES
ENDS = {"Bprime", "D", "F", "V0^ddagger", "V1^ddagger", "V2^ddagger", "V3^ddagger", "bar_F", "bar_lambda_dot+",
        "bar_lambda_dot-", "cprime^ddagger", "lambda_+^ddagger", "phi^ddagger", "psi_+^ddagger", "psi_-"}
def short(n):
    return "V" if n in ("V0", "V1", "V2", "V3") else ("V^" if n.startswith("V") and n.endswith("ddagger") else n)
md = E.GenModes({"k1": (1, 0, 0), "k2": (1, -1, 0), "p1": (0, 1, 0)})
species = {}
for cols in [((0, 1), (1, 1), (1, 0)), ((1, 0), (0, 1), (1, 1)), ((0, 0), (0, 1), (1, 0)), ((1, 1), (1, 0), (0, 1))]:
    for m, c in zip(["k1", "k2", "p1"], cols):
        md.set_colour(m, c)
    for sec in E.SECTORS_ALL:
        V = E.vertex(md, ["-k1", "k2", "p1"], (sec,))
        for mono in V:
            names = [NAMES[g % NP] for g in mono if g != md.eta]
            key = " ".join(sorted(short(n) for n in names))
            nend = sum(1 for n in names if n in ENDS)
            species.setdefault(sec, {})[key] = max(nend, species.get(sec, {}).get(key, 0))
out = {sec: dict(sorted(d.items())) for sec, d in species.items()}
(HERE / "out" / "ch65_species.json").write_text(json.dumps(out, indent=1) + "\n")
for sec, d in out.items():
    print(sec)
    for k, v in d.items():
        print("   ", v, k)
