#!/usr/bin/env python3
"""Stage 27: the Konishi-anomaly coefficient of the article against the literature normalization.

All arithmetic is exact (sympy).  Inputs from the article (conventions of its Appendix A, Euclidean, canonical fields):
  * kernel eq. (all-16-general): s_1[X(x')Y(x'')] = 1/(32 pi^2) int_{T_2} B_phys(X(x_1), Y(x_2)),  area(T_2) = 1/2,
    B_phys(phibar_I, psihat_+^J) = i sqrt2 g^2 (t_C)^K_I (t_E)^J_K c^C_1 c^E_2,   B_phys(fhat_A, c^B) = 4 g^2 C^F_AC C^B_FE c^C_1 c^E_2;
  * soldering d_{+a} c ~ 2 lambdabar_a (eq. Vplus-soldering);
  * tree level: s psihat_+^I = -i sqrt2 d^I Wbar + (gauge rotation),  s c = (g/2) C c c,  s fhat_A > 2 sqrt2 g phibar t_A psihat_+;
  * action: S_phys > int d^2thetabar ( -1/4 kappa Wbar Wbar + Wbar(Phibar) ),  Wbar_a| = lambdabar_a,  tr_R(t_A t_B) = T(R) kappa_AB;
  * chiral half minus antichiral half of the gauge kinetic action = (1/8) kappa eps f f  (up to sign; App. A).
Literature inputs:
  * CDSW, hep-th/0211170, eqs. (1.5), (3.3), (3.4): L = int d^2theta 2 pi i tau S + c.c.,  S = -Tr W W/(32 pi^2),
    Dbar^2 J = Phi dW/dPhi + tr_R(W W)/(32 pi^2) = Phi dW/dPhi - 2 T(R) S  (tr_R = 2 T(R) Tr_F, T(F) = 1/2),
    tau = theta/(2 pi) + 4 pi i/g^2;
  * the axial anomaly of one Weyl fermion in R: Jacobian density alpha g^2/(32 pi^2) tr_R(eps f f) (2 T(R) zero modes);
  * Budzik-Kulp, arXiv:2512.07771v3, eqs. (96), (104) (with footnote 23): Q_1(b^A c^B) = Q_1(beta^A gamma^B)
    = 1/2 f_ACD f_BCE dc^D dc^E, with Q_0 c = 1/2 [c, c], Q_0 b = [c, b] - [gamma, beta];  eq. (28):
    D^2 Jbar = g^2 2C(R)/(16 pi^2) Tr Wbar Wbar.
Optional (rebuilt from the bare vertices by stage52): the DR value of every network of (phibar, psihat_+), (psihat_+, phibar),
(c, fhat), (fhat, c) at theta_1 = theta_2 = 0, against the heat kernel.
Usage: python3 stage27/konishi_norm.py [--engine]  -> stage27/konishi_norm.json"""
import json, sys
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
g, T, kap, pi, alpha = sp.symbols("g T kappa pi alpha", positive=True)
I, s2 = sp.I, sp.sqrt(2)
out = {}

# 1. the article: Q_1(phibar_I psi_+^I) at coincident points, in units of tr_R(lambdabar_a lambdabar^a)
area_T2 = sp.Rational(1, 2)
kernel_cc = sp.Rational(1, 32) / pi**2 * area_T2 * I * s2 * g**2        # coefficient of tr_R(d_{+a}c d_+^a c)
Q1 = sp.simplify(kernel_cc * 2 * 2)                                    # d_{+a} c -> 2 lambdabar_a on both legs
assert sp.simplify(Q1 - I * s2 * g**2 / (16 * pi**2)) == 0             # = Proposition prop:konishi
# s(phibar psihat_+) = -i sqrt2 phibar dWbar + hbar Q1 tr lambdabar lambdabar  =>  [phibar dWbar] = c_art [tr lambdabar lambdabar]
c_art = sp.simplify(Q1 / (I * s2))
out["article"] = dict(kernel_coincident=str(kernel_cc), Q1_on_phibar_psi=str(Q1), relation_coefficient=str(c_art))

# 2. the literature (CDSW), carried to the article's conventions through the action densities
tau_bar = -4 * pi * I / g**2                                           # conjugate holomorphic coupling at theta_YM = 0
Kbar_per_Sbar = -2 * pi * I * tau_bar                                  # antichiral half: Kbar = -2 pi i taubar Sbar
Kbar = -sp.Rational(1, 4) * kap                                        # article: Kbar = -1/4 kappa Wbar Wbar, Wbar| = lambdabar
Sbar = Kbar / Kbar_per_Sbar
c_lit = sp.simplify(2 * T * Sbar / kap / T)                            # [Phibar dWbar] = 2 T(R) [Sbar]; per tr_R = T(R) kappa
out["literature_CDSW"] = dict(Kbar_over_Sbar=str(sp.simplify(Kbar_per_Sbar)), relation_coefficient_per_trR=str(c_lit))
assert sp.simplify(c_lit - c_art) == 0, (c_lit, c_art)

# 3. the axial anomaly: the Konishi Jacobian rescales K by (1 + i alpha r), Kbar by (1 - i alpha r), with r = -2 T Sbar/Kbar
r = sp.simplify(2 * T * (-1 / Kbar_per_Sbar))                          # = g^2 T/(4 pi^2), from the action normalization
jac = sp.simplify(alpha * r * sp.Rational(1, 8))                       # |i alpha r (K - Kbar)_top| per kappa eps f f
abj = alpha * g**2 * T / (32 * pi**2)                                  # per kappa eps f f: alpha g^2/(32 pi^2) tr_R(eps f f)
assert sp.simplify(jac - abj) == 0
out["axial_anomaly"] = dict(rescaling_rate=str(r), jacobian_per_kappa_epsff=str(jac), ABJ_one_Weyl=str(abj))

# 4. Budzik-Kulp: matter bracket / gauge bracket on the same adjoint network
art_ratio = sp.Abs(sp.Rational(1, 32) / pi**2 * area_T2 * I * s2 * g**2) / sp.Abs(sp.Rational(1, 32) / pi**2 * area_T2 * 4 * g**2)
a_c = g                                                                # |c_BK / c|            from s c = (g/2) C c c
a_bg = 2 * s2 * g                                                      # |a_beta a_gamma / a_b| from s fhat > 2 sqrt2 g phibar t psihat
bk_ratio = (sp.Rational(1, 2) * a_c) / (sp.Rational(1, 2) * a_bg)      # Q_1(psihat phibar)/Q_1(fhat c) = a_c a_b/(a_beta a_gamma)
assert sp.simplify(art_ratio - bk_ratio) == 0
out["Budzik_Kulp_ratio"] = dict(article=str(sp.nsimplify(art_ratio)), predicted=str(sp.nsimplify(bk_ratio)))

# 5. Budzik-Kulp eq. (28) in basis-free form: 2 C(R) Tr_F = tr_R  =>  g^2/(16 pi^2) tr_R(Wbar Wbar), as in 2.
out["Budzik_Kulp_eq28"] = "g^2 2C(R)/(16 pi^2) Tr_F(Wbar Wbar) = g^2/(16 pi^2) tr_R(Wbar Wbar) for T(F)=1/2, C(R)=T(R)"

for k, v in out.items():
    print(f"{k:20s} {v}")
print("matched: [phibar_I d^I Wbar] = g^2/(16 pi^2) [tr_R lambdabar lambdabar] in the article and in the literature")

# 6. optional: the DR engine at theta = 0
if "--engine" in sys.argv:
    from collections import Counter
    CH = HERE.parent / "stage26" / "chiral"
    sys.path[:0] = [str(HERE.parent / "stage52"), str(CH), str(CH.parent), str(HERE.parent / "stage25")]
    from vertices import CR
    from loop import sweep
    from pole import evaluate
    import ncell as NC, ntaylor as NT, dpost as DP
    FAMS = NT.fams("P")
    zero = {v: 0 for v in (*DP.al, *DP.be)}

    def at_theta0(acc):
        tot = {}
        for (net, lk, cell), d in acc.items():
            d = sp.expand(sp.sympify(d).subs(zero))
            if cell in ("T1", "T2"):
                v = sp.integrate(sp.integrate(d, (NC.YW, 0, 1 - NC.YC)), (NC.YC, 0, 1))
            else:
                v = d
            tot[(net, lk)] = sp.expand(tot.get((net, lk), 0) + v)
        return {k: v for k, v in tot.items() if v != 0}

    eng = {}
    for name in ("phib:P Psi:P", "Psi:P phib:P", "c f", "f c"):
        X, Y, chans = FAMS[name]
        chans = NT.with_ghost_channels(chans)
        # Rebuild from the original vertices, without untracked pickle files.
        fresh = sweep(X, Y, chans, Counter())
        assert not any(value != 0 for row in evaluate(fresh, npow=0).values()
                       for value in row.values())
        pre = evaluate(fresh)
        dr = at_theta0(NC.dr_densities("gen", X, Y, chans,
                       prefactors=lambda code: (CR.parse_channel(code), pre[code])))
        hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
        hk = at_theta0(NC.hk_densities(X, Y, hk_chans, ["P"]))
        keys = set(dr) | set(hk)
        eng[name] = {str(k): dict(DR=str(dr.get(k, 0)), HK=str(hk.get(k, 0)),
                                  equal=sp.expand(dr.get(k, 0) - hk.get(k, 0)) == 0) for k in sorted(keys, key=str)}
        assert keys and all(v['equal'] for v in eng[name].values())
        print(f"{name:14s} theta=0: {len(keys)} network x letter entries, DR = HK: {all(v['equal'] for v in eng[name].values())}")
    out["engine_theta0"] = eng

json.dump(out, open(HERE / "konishi_norm.json", "w"), indent=1)
