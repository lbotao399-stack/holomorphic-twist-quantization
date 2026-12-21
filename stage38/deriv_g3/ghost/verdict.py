#!/usr/bin/env python3
"""Stage 38 / deriv_g3 / ghost: standalone checker (numpy only).  Re-derives the redefinition verdict from the saved
compressed linear systems
  ghost/out/system_00.npz       (ghost38.py 0 0)       control m = n = 0
  ghost/out/system_min_A0.npz   (ghost_min.py A 0)     word A, all redefinition columns + the nine Wch' Lorentz types
  ghost/out/system_min_B0.npz   (ghost_min.py B 0)     word B, same
  ghost/out/system_cov_A0.npz   (ghost_cov.py)         word A + identification columns C_A, C_B, Delta, dY0, y_B
Each npz holds, per channel block (g2 = (lb,V) at g^2, g3 = (lb,V,V) at g^3, g3c = (c,V,V) at g^3), a matrix R whose
column 0 is the target (two-site data - lift) and column 1+j the j-th generator, with R^H R = M^H M for the full
(monomial x colour sample) matrix M: every residual and rank below is that of the uncompressed joint system.
  python3 verdict.py --write   -> ../out/ghost_verdict.json
  python3 verdict.py           -> recompute and compare with ../out/ghost_verdict.json (PASS/FAIL per item)"""
import json, sys
from fractions import Fraction
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from checked_matvec import matvec

SYS = Path(__file__).resolve().parent / "out"
VERDICT = Path(__file__).resolve().parent.parent / "out" / "ghost_verdict.json"
BL = ("g2", "g3", "g3c")
V3 = ["X1", "X2", "covexact", "Y3", "Zlb", "Zc"]       # every allowed redefinition + E-terms (see README)
TOL = 1e-9
KAPPA_P = 0.25                                          # fixed by the control, re-derived below
L8 = "Wch'[{}] L8 V_b lb_a (d^a f)"
REP = {"A": {"xyz": 0.5, "xzy": 0.5}, "B": {"yxz": -0.5, "zxy": -0.5}}
ZCLEAN = ["Znat d_b on V", "Znat d_b on L", "Z_lb[d on V, b on L] [FF_ue_Xd]"]


def rank(M):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > TOL * s[0]).sum()) if s.size and s[0] > 0 else 0


def frac(x):
    return str(Fraction(float(np.real(x))).limit_denominator(2000))


class System:
    def __init__(self, name, kP=None):
        z = np.load(SYS / name)
        self.B = {k: z[k] for k in BL}
        self.names, self.groups = list(z["names"]), list(z["groups"])
        self.y = np.concatenate([self.B[k][:, 0] for k in BL])
        if kP is not None:
            self.y = self.y - kP * self.col(self.names[self.groups.index("P")])

    def cols(self, use, extra=()):
        idx = [i for i, g in enumerate(self.groups) if g in use] + [self.names.index(n) for n in extra]
        return np.vstack([self.B[k][:, [1 + i for i in idx]] for k in BL]), idx

    def col(self, n):
        j = self.names.index(n)
        return np.concatenate([self.B[k][:, 1 + j] for k in BL])

    def fit(self, use, target, extra=()):
        G, idx = self.cols(use, extra)
        x, *_ = np.linalg.lstsq(G, target, rcond=None)
        r = target - matvec(G, x)
        nb = [self.B[k].shape[0] for k in BL]
        blocks = {k: float(np.linalg.norm(r[sum(nb[:i]):sum(nb[:i + 1])])) for i, k in enumerate(BL)}
        return float(np.linalg.norm(r)), blocks, dict(zip(idx, x))

    def rep(self, pat):
        return sum(c * self.col(L8.format(p)) for p, c in REP[pat].items())


def derive():
    v = {}
    # ---- control m = n = 0: E-terms + the paper's pair term P, every channel, no other redefinition
    s0 = System("system_00.npz")
    r, blk, x = s0.fit(["X1", "X2", "P"], s0.y)
    kP = x[s0.groups.index("P")]
    v["control_m0"] = dict(resid=r, resid_blocks=blk, kappa_P_engine=frac(kP), kappa_P_float=float(kP.real),
                           kappa_P_paper="-(g^2/4pi^2) * kappa_P = -g^2/16pi^2 (the coefficient of the fixed delta_1(c f~) pair term)",
                           resid_without_P_with_Y3=s0.fit(["X1", "X2", "Y3"], s0.y)[0], target_norm=float(np.linalg.norm(s0.y)))
    # ---- words A and B: rank argument, obstruction, removable part
    for pat in "AB":
        s = System(f"system_min_{pat}0.npz", KAPPA_P)
        G, _ = s.cols(V3)
        d = dict(n_columns_V3=G.shape[1], target_norm=float(np.linalg.norm(s.y)))
        d["rank_image_V3"] = rank(G)
        d["rank_image_V3_plus_target"] = rank(np.hstack([G, s.y[:, None]]))
        d["resid_target_on_V3"], d["resid_target_on_V3_blocks"], _ = s.fit(V3, s.y)
        repv = s.rep(pat)
        d["obstruction_engine"] = {L8.format(p): frac(c) for p, c in REP[pat].items()}
        d["rank_V3_plus_obstruction"] = rank(np.hstack([G, repv[:, None]]))
        d["resid_obstruction_on_V3"] = s.fit(V3, repv)[0]
        d["resid_target_minus_obstruction_on_V3"] = s.fit(V3, s.y - repv)[0]
        six = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]
        d["rank_V3_plus_six_L8"] = rank(np.hstack([G] + [s.col(L8.format(p))[:, None] for p in six]))
        y2 = s.y - repv
        r, blk, x = s.fit(["X1", "X2", "covexact"], y2, ZCLEAN)
        Ge, _ = s.cols(["X1", "X2", "covexact"])
        Gz, _ = s.cols(["X1", "X2", "covexact"], ZCLEAN)
        d["removable_part"] = {
            "E + covexact + Z(alpha, beta, gamma)": dict(resid=r, resid_blocks=blk,
                                                        Z_engine={n: frac(x[s.names.index(n)]) for n in ZCLEAN},
                                                        Z_unique_mod_E_cov=rank(Gz) - rank(Ge) == 3),
            "E + covexact + natural Z (alpha, beta free), no Y3": s.fit(["X1", "X2", "covexact", "Znat"], y2)[0],
            "E + covexact + Y3 + natural Z (alpha, beta free)": s.fit(["X1", "X2", "covexact", "Y3", "Znat"], y2)[0],
            "E + covexact + Y3, no Z": s.fit(["X1", "X2", "covexact", "Y3"], y2)[0],
            "E + covexact only": s.fit(["X1", "X2", "covexact"], y2)[0]}
        d["variants_on_full_target"] = {
            "no Z (E, covexact, Y3)": s.fit(["X1", "X2", "covexact", "Y3"], s.y)[0],
            "natural Z + Y3": s.fit(["X1", "X2", "covexact", "Y3", "Znat"], s.y)[0],
            "lbar-type Z + Y3": s.fit(["X1", "X2", "covexact", "Y3", "Zlb"], s.y)[0],
            "all (V3)": d["resid_target_on_V3"],
            "V3 + P free": s.fit(V3 + ["P"], s.y)[0],
            "V3 + relaxed (dc)f pair (Wsplit)": s.fit(V3 + ["Wsplit"], s.y)[0]}
        Gw, _ = s.cols(V3 + ["Wsplit"])
        d["relaxed_rule_rank"] = [rank(Gw), rank(np.hstack([Gw, s.y[:, None]]))]
        v[pat] = d
    # ---- identification: obstruction = - (connection on the open index) applied to the m = n = 0 kernel
    s = System("system_cov_A0.npz", KAPPA_P)
    n = np.linalg.norm
    CA, CB = s.col("C_A = F_AXu V_b^X lift0_uB"), s.col("C_B = F_BXv V_b^X lift0_Av")
    Dl, dY0, yB = s.col("Delta = lift_A + lift_B - iP lift0"), s.col("dY0 = iP (target_0 - 1/4 P_0)"), s.col("y_B")
    f = lambda t: s.fit(V3, t)[0]
    v["identification"] = {
        "|rep_A + C_A| (polynomial identity)": float(n(s.rep("A") + CA)), "|C_A|": float(n(CA)),
        "|rep_B + C_B| (polynomial identity)": float(n(s.rep("B") + CB)), "|C_B|": float(n(CB)),
        "y_A + C_A mod image": f(s.y + CA), "y_B + C_B mod image": f(yB + CB),
        "y_A mod image": f(s.y), "y_B mod image": f(yB),
        "|y_A + y_B - dY0 + Delta| (bookkeeping)": float(n(s.y + yB - dY0 + Dl)),
        "dY0 mod image (d of the solved m=n=0 problem)": f(dY0),
        "Delta mod image": f(Dl), "Delta - C_A - C_B mod image": f(Dl - CA - CB),
        "y_A + y_B + C_A + C_B mod image": f(s.y + yB + CA + CB)}
    return v


def check(v, ref):
    ok = True

    def t(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(("PASS " if cond else "FAIL ") + name)
    c = v["control_m0"]
    t("control m=n=0: E + P solves all channels", c["resid"] < 1e-10)
    t("control: kappa_P = 1/4 (paper -g^2/16pi^2)", c["kappa_P_engine"] == "1/4")
    t("control: without P not solvable (even with Y3)", c["resid_without_P_with_Y3"] > 1e-3)
    for pat in "AB":
        d = v[pat]
        rp = d["removable_part"]["E + covexact + Z(alpha, beta, gamma)"]
        t(f"{pat}: target outside the image (rank +1)", d["rank_image_V3_plus_target"] == d["rank_image_V3"] + 1)
        t(f"{pat}: obstruction outside the image (rank +1)", d["rank_V3_plus_obstruction"] == d["rank_image_V3"] + 1)
        t(f"{pat}: target - obstruction in the image", d["resid_target_minus_obstruction_on_V3"] < 1e-10)
        t(f"{pat}: six L8 chains independent mod image", d["rank_V3_plus_six_L8"] == d["rank_image_V3"] + 6)
        t(f"{pat}: removable part = E + covexact + Z(1/12, 1/6, 1/2), Z unique", rp["resid"] < 1e-10 and rp["Z_unique_mod_E_cov"])
        t(f"{pat}: natural Z alone insufficient", d["removable_part"]["E + covexact + Y3 + natural Z (alpha, beta free)"] > 1e-3)
        t(f"{pat}: relaxed (dc)f rule does not remove the obstruction", d["relaxed_rule_rank"][1] == d["relaxed_rule_rank"][0] + 1)
        if ref:
            t(f"{pat}: Z coefficients as stored", rp["Z_engine"] == ref[pat]["removable_part"]["E + covexact + Z(alpha, beta, gamma)"]["Z_engine"])
            t(f"{pat}: ranks as stored", d["rank_image_V3"] == ref[pat]["rank_image_V3"])
    i = v["identification"]
    t("rep_A = -C_A and rep_B = -C_B as polynomials",
      i["|rep_A + C_A| (polynomial identity)"] < 1e-10 and i["|rep_B + C_B| (polynomial identity)"] < 1e-10)
    t("y_A + C_A and y_B + C_B in the image", i["y_A + C_A mod image"] < 1e-10 and i["y_B + C_B mod image"] < 1e-10)
    t("bookkeeping y_A + y_B = dY0 - Delta", i["|y_A + y_B - dY0 + Delta| (bookkeeping)"] < 1e-10)
    t("d of the m=n=0 problem in the image", i["dY0 mod image (d of the solved m=n=0 problem)"] < 1e-10)
    t("Delta = C_A + C_B mod image, Delta not in the image",
      i["Delta - C_A - C_B mod image"] < 1e-10 and i["Delta mod image"] > 1e-3)
    print("VERDICT:", "all checks PASS" if ok else "some checks FAIL")
    return ok


PAPER = {
    "dictionary": "Paper I coefficient = -(g^k/4pi^2) x engine coefficient, F -> C, delta -> kappa (checked: kappa_P = 1/4 <-> -g^2/16pi^2)",
    "K_AB (m=n=0 two-letter class)": "K_AB = (g^2/8pi^2) (C_AEU C^U_BG + C_AGU C^U_BE) (nabla_{+a} f_{++}^E) lbar^{aG}"
                                     "  [= thm:alld line 3 at x'=x'', int_R1 = 1/2, d c -> -2 lbar; contraction of thm:alld]",
    "obstruction, word A = (d_{+b} f~)_A f~_B": "R_A = -g C_AXU V_{+b}^X K^U_B = -g [V_{+b}, K_{.B}]_A "
        "= -(g^3/8pi^2) C_AXU (C^U_EW C^W_BG + C^U_GW C^W_BE) V_{+b}^X (d_{+a} f_{++}^E) lbar^{aG}",
    "obstruction, word B = f~_A (d_{+b} f~)_B": "R_B = -g C_BXV V_{+b}^X K_A^V = -g [V_{+b}, K_{A.}]_B",
    "meaning": "(d_{+b} f~)_A = (nabla_{+b} f~)_A - g [V_{+b}, f~]_A: R is the connection term of the open index carried "
               "through the m=n=0 class; s08:eq:lift puts nabla on the open-colour letter as well",
    "delta_1(c d f~) pair term (Phi^dd = 0)": "delta_1(c^U d_{+b} f~_X) - c^U delta_1(d_{+b} f~_X) = -(g^2/4pi^2) C^U_EG C_XD^G "
        "[1/12 (d_{+b} V_{+a}^E) lbar^{aD} + 1/6 V_{+a}^E d_{+b} lbar^{aD} + 1/2 (d_{+a} V_+^{aE}) lbar_b^D]"
        " = -(g^2/48pi^2) C^U_EG C_XD^G [(d_b V_a^E) lbar^{aD} + 2 V_a^E d_b lbar^{aD} + 6 (d_a V^{aE}) lbar_b^D]",
}


if __name__ == "__main__":
    v = derive()
    if "--write" in sys.argv:
        v["paper_normalisation"] = PAPER
        json.dump(v, open(VERDICT, "w"), indent=1)
        print(json.dumps(v, indent=1))
        sys.exit(0 if check(v, None) else 1)
    ref = json.load(open(VERDICT))
    sys.exit(0 if check(v, ref) else 1)
