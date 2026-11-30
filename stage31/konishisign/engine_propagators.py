#!/usr/bin/env python3
"""Stage 31 / konishisign: the two propagator implementations of the Stage 23 Konishi triangle
(stage23/manuscript_konishi.py: triangle = one marked cut + 'cross_propagator' + 'physical_propagator').
The signaudit measured only MC.physical_propagator (= -d_P).  Here both implementations are applied to the same
single contractions phi(k1)phibar(-k1), psi_+(k1)psibar(-k1), and compared with the Gaussian contraction of
exp(-S_free/hbar) of the engine's own quadratic action, with Grassmann order taken into account:
for S_free = c x_a x_b (a < b in the engine's monomial order) the exp(-S) contraction of the monomial x_a x_b is
+1/c for bosons and -1/c for fermions."""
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
built = MC.build(md)
free = built["free"]
edge = MC.edge_space(md, 1)
DG = S.derivation(md.lifted(data, "G0", ["k1", "-k1"])[0], 1)
q2 = sum((MK.Exact.var(i) * MK.Exact.var(i) for i in range(4)), MK.Exact())
gidx = lambda mode, f: md.idx[mode] * MC.NP + f
out = {}
for label, (f1, f2) in {"phi(k1) phibar(-k1)": (12, 16), "psi_+(k1) psibar_+dot(-k1)": (13, 17),
                        "psi_+(k1) psibar_-dot(-k1)": (13, 18), "psi_-(k1) psibar_+dot(-k1)": (14, 17)}.items():
    a, b = gidx("k1", f1), gidx("-k1", f2)
    left, right = {(a,): MK.Exact.const(1)}, {(b,): MK.Exact.const(1)}
    mono = tuple(sorted((a, b)))
    c = free.get(mono)
    pp = MC.physical_propagator(md, edge, DG, S.mul(left, right))
    cp = MK.cross_propagator(md, edge, DG, left, right)
    row = {"S_free coefficient c of the sorted monomial": str(c.sym()) if c else "0",
           "physical_propagator(x_a x_b)": {str(k): str(v.sym()) for k, v in pp.items()},
           "cross_propagator(x_a, x_b)": {str(k): str(v.sym()) for k, v in cp.items()},
           "order of (a,b) equals sorted order": (a, b) == mono}
    if c and () in pp and () in cp:
        cs = sp.simplify(c.sym())
        odd = MC.PARITY[f1] == 1
        gauss = (-1 if odd else 1) * (1 if (a, b) == mono else (-1 if odd else 1)) / cs   # exp(-S) contraction
        row["exp(-S) Gaussian contraction of x_a x_b (x q^2 heat-kernel factor)"] = str(sp.simplify(gauss * q2.sym()))
        row["physical_propagator / exp(-S) Gaussian"] = str(sp.simplify(pp[()].sym() / (gauss * q2.sym())))
        row["cross_propagator / exp(-S) Gaussian"] = str(sp.simplify(cp[()].sym() / (gauss * q2.sym())))
    out[label] = row
print(json.dumps(out, indent=1))
(HERE / "out" / "engine_propagators.json").write_text(json.dumps(out, indent=1) + "\n")
