"""Old (Stage 26 adjoint, full-d continuation) vs new (chiral path, 4d matter continuation) for f phibar on gl(3):
full colour tensors per mechanism, coefficient of one kinematic monomial at derivative order 0."""
import sys, pickle
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import numpy as np, sympy as sp
import ccompare as CC, cring as CR, rep as RP, dpost as DP, analyze as AN
import tensor_diag as TD

mdl = RP.model("gl3_adj")
mono = sp.sympify("PB0*cc1*b1*c2")
def tensor_from(data, parts, spaces):
    ext = data["externals"]
    fin = DP.taylor_fast(data, 0, parts)
    T = 0
    for ck, e in fin.items():
        subs = {}
        for leg, (f, _, _) in enumerate(ext):
            h = AN.bp if leg == 0 else AN.cp
            if f == "L":
                lb = AN.lb0 if leg == 0 else AN.lb1
                v = CC.u if leg == 0 else CC.w
                subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
        ee = sp.expand(e.subs(subs, simultaneous=True))
        ee = sp.expand(ee.subs({CC.u: sp.I / 2 * CC.cc[0], CC.w: sp.I / 2 * CC.cc[1]}, simultaneous=True))
        for leg, (f, _, _) in enumerate(ext):
            if f.startswith("Sb"):
                ee = ee * CC.PB[leg]
        if ee == 0:
            continue
        coef = complex(sp.Poly(ee, *sorted(ee.free_symbols, key=str)).coeff_monomial(mono))
        if coef:
            T = T + coef * CR.colour_tensor(ck, mdl, list(zip("ABCD", spaces)))
    return T

new = pickle.load(open("out/gl3_adj_f_phib-P1_SbP1.L.pkl", "rb"))
old = pickle.load(open("../out/fpm_f_phib_Sb.L_g2.pkl", "rb"))
old["externals"] = [("SbP1" if f == "Sb" else f, i, c) for f, i, c in old["externals"]]
sp4 = ["adj"] * 4
for parts_new, parts_old, label in [(["E"], ["E"], "E"), (["DS"], ["Delta"], "Delta (SUSY)"), (["DB", "DB_mix"], [], "Delta_BRST"),
                                    (["E", "DS", "DB", "DB_mix"], ["E", "Delta"], "total")]:
    Tn = tensor_from(new, [p for p in parts_new if p in new["results"]], sp4)
    To = tensor_from(old, parts_old, sp4) if parts_old else 0
    print(f"{label:14s} |new| {np.abs(Tn).max() if np.ndim(Tn) else 0:.4f}  |old| {np.abs(To).max() if np.ndim(To) else 0:.4f}  |new-old| {np.abs(np.asarray(Tn) - np.asarray(To)).max():.4f}")
H = TD.hk_tensor("gl3_adj", "f", "phib:P1", "SbP1.L", mono)
print("old total vs HK formula |diff|:", round(float(np.abs(tensor_from(old, ['E','Delta'], sp4) - H).max()), 6))
