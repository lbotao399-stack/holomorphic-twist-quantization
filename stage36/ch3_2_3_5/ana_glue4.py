#!/usr/bin/env python3
"""Ch3-2 (2): independent check of the explicit VV lambda^dd coefficient of B_glue at order g^4 (channel
(lambdabar, V, V, V), pentagons and boxes), kappa-contracted.  At g^4 B_glue can have no new term (three V_+ carry an
odd number of dotted indices), so the g^4 data must equal 1.5*[4T1 + 4/3 T2 - 2/3 T3 + beta T4]_{g^4} (engine units)
with the SAME beta as at g^3.  Also: insertion-split (lin x lin, lin x nl, nl x nl) sums for the article's
-7/48 + 19/48 - 30/48 = -3/8.  -> out/glue4_fit.json"""
import json, warnings
import numpy as np
import lib36 as L, ops36 as O
import ana_glue as G
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "ff4_offshell.json"))
ext4 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E"), ("V", 3, "G")]
free = ["C", "D", "E", "G"]
syms = L.syms_for(ext4)
tot, split = {}, {}
for lab, ent in d["g4_LVVV"].items():
    cd = G.kappa(L.to_cdict(ent))
    tot = L.add_cdict(tot, cd)
    X = lab.split(" :: ")[1].split(",")[0]
    key = {"Ef_lin*f_lin": "lin x lin", "f_lin*Ef_lin": "lin x lin", "Ef_nl*f_nl": "nl x nl", "f_nl*Ef_nl": "nl x nl"}.get(X, "lin x nl")
    split[key] = L.add_cdict(split.get(key, {}), cd)
basis = G.mes(ext4)
sample = L.colour_sample(4, 600)
mi = {}
vs = [L.vectorize(b, free, sample, syms, mi) for _, b in basis]
tv = L.vectorize(tot, free, sample, syms, mi)
ns, nm = len(sample), len(mi)
def flat(v):
    y = np.zeros(nm * ns, dtype=complex)
    for m, x in v.items():
        y[mi[m] * ns:(mi[m] + 1) * ns] = x
    return y
A = np.array([flat(v) for v in vs]).T
y = flat(tv)
out = {"rank_T_g4": int(np.linalg.matrix_rank(A, tol=1e-8)), "norm_total": float(np.linalg.norm(y))}
u, s, vh = np.linalg.svd(A, full_matrices=False)
out["singular_values"] = [float(x) for x in s]
for beta_art, beta in [("1/6 (article)", 0.25), ("1/2 (from g^3)", 0.75)]:
    out["resid_beta_" + beta_art] = float(np.abs(y - A @ np.array([6, 2, -1, beta])).max())
r, *_ = np.linalg.lstsq(A, y, rcond=None)
out["lstsq"] = [str(L.qround(x)) for x in r]
out["lstsq_resid"] = float(np.abs(y - A @ r).max())
# best beta with (6, 2, -1) fixed
res0 = y - A[:, :3] @ np.array([6, 2, -1])
b = np.vdot(A[:, 3], res0) / np.vdot(A[:, 3], A[:, 3])
out["best_beta_engine"] = str(L.qround(b)); out["best_beta_resid"] = float(np.abs(res0 - b * A[:, 3]).max())
out["best_beta_article_units"] = str(L.qround(b / (-0.25 * G.C2)))
# insertion split: projection of each part onto the total (ratio) for the -7/48 + 19/48 - 30/48 claim
for k, cd in split.items():
    v = flat(L.vectorize(cd, free, sample, syms, mi))
    out["split_" + k] = dict(ratio_to_total=str(L.qround(np.vdot(y, v) / np.vdot(y, y))),
                             resid_vs_total=float(np.abs(v - (np.vdot(y, v) / np.vdot(y, y)) * y).max()))
print(json.dumps(out, indent=1))
json.dump(out, open(L.OUT / "glue4_fit.json", "w"), indent=1)

# decomposition of the g^4 total (normalized to -3/8 as in the article) into class and B parts
yn = y / (-0.25 * G.C2)                  # article units
tvals = [np.vdot(yn, A[:, k]) / np.vdot(yn, yn) for k in range(4)]   # A_k = t_k * yn  (rank 1)
norm = -3 / 8                           # article's total in its units
dec = {"4T1 (class)": 4 * tvals[0], "4/3 T2": 4 / 3 * tvals[1], "-2/3 T3": -2 / 3 * tvals[2],
       "1/6 T4": tvals[3] / 6, "1/2 T4": tvals[3] / 2}
dec = {k: str(L.qround(v * norm)) for k, v in dec.items()}
print("g^4 decomposition in the article's normalization (total -3/8):", dec)
out["g4_decomposition_article_norm"] = dec
json.dump(out, open(L.OUT / "glue4_fit.json", "w"), indent=1)
