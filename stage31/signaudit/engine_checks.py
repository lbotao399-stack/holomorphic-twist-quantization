#!/usr/bin/env python3
"""Stage 31 sign audit, T4: which Boltzmann weight do the Stage 23-26 engines actually use?

(a) Stage 23/24 heat-kernel engine (stage23/manuscript_cubic.py): compare MC.physical_propagator on a pair
    phi(k1) phibar(-k1) with the Gaussian contraction of exp(-S_free/hbar), S_free = the engine's own literal
    quadratic action build(md)["free"] (manuscript L-mat: -tr(d phibar d phi) + ...).  Also record the Laplacian and
    bracket formulas the engine uses.
(b) Stage 25/26 DR engine (stage25/analyze.py glN basis): structure constants F_abc = tr(t_a[t_b,t_c]) are purely
    imaginary and F_acd F_bcd = -2N delta_ab, so the validation ratios "in units g^2 F F" of stage25/results.json
    translate into Z-factor signs.
Light: one small process, measured with /usr/bin/time -l (out/engine_checks.time).
"""
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "stage23"))
sys.path.insert(0, str(ROOT / "stage4"))
import manuscript_cubic as MC                                   # noqa: E402
from manuscript_exact import Exact                              # noqa: E402

res = {}

# ---------------------------------------------------------------- (a) heat-kernel engine propagator sign
md = MC.Modes()
S = md.S
data = {kind: MC.free.data(kind) for kind, _ in MC.BLOCKS}
built = MC.build(md)
free = built["free"]
edge = MC.edge_space(md, 1)
DG = S.derivation(md.lifted(data, "G0", ["k1", "-k1"])[0], 1)
q2 = sum((Exact.var(i) * Exact.var(i) for i in range(4)), Exact())


def g(mode, field):
    return md.idx[mode] * MC.NP + field


rows = {}
for label, (f1, m1, f2, m2) in {"phi(k1) phibar(-k1)": (12, "k1", 16, "-k1"),
                                 "phibar(k1) phi(-k1)": (16, "k1", 12, "-k1"),
                                 "F(k1) Fbar(-k1)": (15, "k1", 19, "-k1")}.items():
    a, b = g(m1, f1), g(m2, f2)
    mono = tuple(sorted((a, b)))
    coeff_free = free.get(mono)
    pp = MC.physical_propagator(md, edge, DG, S.mul({(a,): Exact.const(1)}, {(b,): Exact.const(1)}))
    rows[label] = {"engine quadratic action coefficient c (S_free contains c * pair)": str(coeff_free.sym() if coeff_free else 0),
                   "physical_propagator(pair)": {str(k): str(v.sym()) for k, v in pp.items()},
                   "q^2": str(q2.sym())}
    if coeff_free and () in pp:
        c = sp.simplify(coeff_free.sym())
        p = sp.simplify(pp[()].sym())
        # Gaussian of exp(-c u v / hbar): <u v> = hbar / c.  The engine density carries the heat-kernel factor
        # int dt e^{-t q^2} = 1/q^2 separately (integral table), so compare p / q^2 with 1/c.
        rows[label]["(physical_propagator / q^2) * c"] = str(sp.simplify(p / q2.sym() * c))
res["(a) Stage 23 physical_propagator vs Gaussian of exp(-S_free/hbar)"] = rows
res["(a) engine formulas"] = {
    "Delta_phys = -stage2 superpoly.laplacian(1) = sum (-1)^{|Phi|+1} d_l/dPhi d_l/dPhi^dd": "= article eq:costello-Delta-tau",
    "physical_heat(F,G) = -legacy(F,G) for even F = F<-d/dPhi^dd d/dPhi G - F<-d/dPhi d/dPhi^dd G": "= article bracket (Q phi^dd = -(-nabla^2) phi)",
    "vertices": "MC.vertices = +S_int (literal transcription of L-vec, L-mat, L-pot, L-bv-xi with tr), no factor -1",
    "triangle": "manuscript_konishi.triangle: Delta_phys o P_phys o P_phys (O I1 I2), declared s_1(eta O) = +this",
}

# ---------------------------------------------------------------- (b) DR engine colour basis
sys.path.insert(0, str(ROOT / "stage25"))
import analyze as AN                                            # noqa: E402
cb = {}
for N in (2, 3, 4):
    t = AN.glN(N)
    F = np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("aij,cjk,bki->abc", t, t, t)
    FF = np.einsum("acd,bcd->ab", F, F)
    traceless = [i for i in range(len(t)) if abs(np.trace(t[i])) < 1e-12]
    cb[f"gl({N})"] = {"tr(t_a t_b) = delta_ab": bool(np.allclose(np.einsum("aij,bji->ab", t, t), np.eye(len(t)))),
                      "max |Re F|": float(abs(F.real).max()), "max |Im F|": float(abs(F.imag).max()),
                      "F F on traceless generators / (2N)": sorted({round(float(FF[i, i].real) / (2 * N), 9) for i in traceless})}
res["(b) Stage 25 colour basis (analyze.glN)"] = cb
val = json.loads((ROOT / "stage25" / "results.json").read_text())["validation"]
res["(b) Stage 25 validation ratios (units g^2 F F / 16pi^2 eps)"] = val
k = sp.Symbol("k_eps", positive=True)    # g^2 N / (16 pi^2 eps) > 0 for real g
FFunit = -2                               # F F = -2N  ->  one unit of g^2 F F/(16pi^2 eps) = -2 k_eps
res["(b) implied Z-factors (Z - 1 = -pole/tree), k_eps = g^2 N/(16 pi^2 eps)"] = {
    "Z_lambda - 1": str(-val["gaugino pole / tree (units g^2 F F/16pi^2 eps)"] * FFunit * k),
    "Z_c - 1": str(-val["ghost pole / tree"] * FFunit * k),
    "Z_V - 1 (= +eps_hat as stated in stage25/README)": str(val["gluon pole: coefficient of p^2 delta - p p (all loops)"] * FFunit * k),
    "compact gauge theory, real g, Feynman gauge (textbook)": "Z_lambda - 1 = -2 k_eps, Z_c - 1 = +k_eps, Z_V - 1 = +2 k_eps (C_A = 2N in this normalization)",
}

print(json.dumps(res, indent=1, default=str))
(OUT / "engine_checks.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
