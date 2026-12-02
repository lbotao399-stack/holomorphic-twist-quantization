#!/usr/bin/env python3
"""Stage 34 / abelian: exact checks behind the inertness of the Fayet-Iliopoulos vertex zeta_a int d^4x D^a.

The FI vertex has one leg, the auxiliary field D^a at zero momentum.  In Costello's regularization
P(eps, L)(k) = G(k) D_{eps,L}(k), with D_{eps,L}(0) = L - eps, so a graph containing the FI vertex is nonzero only if
G(0) has an entry in the row or column of D or D^dagger.  This script reads the engine's gauge-fixing operators
(stage24/q1_pairs DATA: G0 = standard gauge, GS = split gauge, GH, and the contact homotopy h) and records:
  (1) all entries of G0(0), GS(0) (both blocks): none touches D or D^dagger;
  (2) the entries of h in the rows/columns of D, D^dagger (the contact that the t'-path turns on at zero momentum):
      D is paired with lambda_+ / lambda^{dagger +} only;
  (3) the heat-kernel tadpole of the D vertex: int d^4k/(2pi)^4 D_{eps,L}(k) = (1/16 pi^2)(1/eps - 1/L).
Writes out/fi_check.json.
"""
from pathlib import Path
import json, sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

D = E.DATA
Q = E.MC.free.Q
zero = {q: 0 for q in Q}
res = {}
for kind in ("vector", "chiral"):
    names = D[kind]["names"]
    for key in ("G0", "GS", "GH", "h"):
        M = D[kind][key].subs(zero)
        nz = [[names[i], names[j], str(M[i, j])] for i in range(M.shape[0]) for j in range(M.shape[1]) if M[i, j] != 0]
        res[f"{kind} {key}(k=0) nonzero entries"] = nz
dnames = {"D", "D^+"}
for key in ("G0", "GS", "GH"):
    for kind in ("vector",):
        bad = [e for e in res[f"{kind} {key}(k=0) nonzero entries"] if e[0] in dnames or e[1] in dnames]
        res[f"{key}(0): entries touching D or D^dagger"] = bad
        assert not bad
names = D["vector"]["names"]
hfull = D["vector"]["h"]
res["h (all k): entries touching D or D^dagger"] = [[names[i], names[j], str(sp.factor(hfull[i, j]))]
                                                    for i in range(hfull.shape[0]) for j in range(hfull.shape[1])
                                                    if hfull[i, j] != 0 and (names[i] in dnames or names[j] in dnames)]
# (3) tadpole: int d^4k/(2pi)^4 int_eps^L exp(-t k^2) dt = int_eps^L dt / (16 pi^2 t^2)
t, eps, L = sp.symbols("t eps L", positive=True)
res["(1/16pi^2)^-1 int d^4k D_{eps,L}(k)/(2pi)^4"] = str(sp.simplify(sp.integrate(1 / t**2, (t, eps, L))))
(HERE / "out" / "fi_check.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({k: v for k, v in res.items() if "touching" in k or "tadpole" in k or "int d^4k" in k}, indent=1))
