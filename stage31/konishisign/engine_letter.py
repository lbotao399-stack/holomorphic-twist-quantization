#!/usr/bin/env python3
"""Stage 31 / konishisign: which BV letter is closed under the Stage 23 engine's own free differential?
The article (ch05 eq:letters-as-hol) uses psihat_+ = psi_+ - i sqrt2 Fbar^dd, closed because Q_- psi_+ = +i sqrt2 F and
{S, Fbar^dd} = -dS/dFbar = F + dWbar.  The engine (stage23/manuscript_konishi.py) uses psi_+ + i sqrt2 Fbar^dd.
If only the engine's letter is closed under the engine's M, the engine's free BV conventions are not the article's."""
import json, sys
from pathlib import Path
import sympy as sp
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage23"))
sys.path.insert(0, str(ROOT / "stage4"))
import manuscript_konishi as MK          # noqa: E402
MC = MK.MC
md = MK.TriangleModes()
S = md.S
data = {kind: MC.free.data(kind) for kind, _ in MC.BLOCKS}
Mder = S.derivation(md.lifted(data, "M", ["k1", "-k3"])[0], 1)


def op(sign):
    eta = {(md.eta,): MK.Exact.const(1)}
    out = {}
    for barred, chiral in (("-k3", "k1"), ("k1", "-k3")):
        bar = {(md.idx[barred] * MC.NP + 16,): MK.Exact.const(1)}
        hat = {(md.idx[chiral] * MC.NP + 13,): MK.Exact.const(1),
               (md.idx[chiral] * MC.NP + 39,): MK.Exact.const(sign * sp.I * sp.sqrt(2))}
        out = S.add(out, S.mul(eta, S.mul(bar, hat)))
    return out


res = {}
for label, sgn in (("engine letter psi_+ + i sqrt2 Fbar^dd", +1), ("article letter psi_+ - i sqrt2 Fbar^dd", -1)):
    r = Mder(op(sgn))
    res[label + ": closed under the engine's free differential M"] = not r
    if r:
        res[label + ": M(eta O) (first terms)"] = [{"fields": md.describe(m), "coefficient": str(c.sym())}
                                                   for m, c in list(r.items())[:4]]
# the engine's M on single letters psi_+(k1) and Fbar^dd(k1)
for f, nm in ((13, "psi_+"), (39, "Fbar^dd"), (35, "F^dd")):
    x = {(md.idx["k1"] * MC.NP + f,): MK.Exact.const(1)}
    r = Mder(x)
    res[f"engine M({nm}(k1))"] = [{"fields": md.describe(m), "coefficient": str(c.sym())} for m, c in r.items()]
print(json.dumps(res, indent=1))
(HERE / "out" / "engine_letter.json").write_text(json.dumps(res, indent=1) + "\n")
