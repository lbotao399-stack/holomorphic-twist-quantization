#!/usr/bin/env python3
"""Stage 31 / konishisign: the superspace steps of the Chapter 8 chain (prop:konishi-norm), checked by exact
Grassmann algebra in the conventions of article_rewrite Appendix A (eq:app-superspace-derivs, eq:app-superfields).

Checked:
  S1  Wbar_adot := -1/4 D^2 Dbar_adot V_WZ (linear part of -(1/8g) D^2(e^{-2gV} Dbar e^{2gV})): lowest component lambdabar_adot,
      thetabar component -thetabar_adot D + (f-terms);  W_a := +1/4 Dbar^2 D_a V_WZ: lowest component lambda_a.
  S2  Kbar := -1/4 Wbar_adot Wbar^adot:  Kbar| = -1/4 lambdabar_adot lambdabar^adot,  int d^2thetabar Kbar ⊃ -1/4 D^2
      (with the chiral half: -1/2 D^2 = the D-term of L_vec, the same sign as -Fbar F of L_mat: both physical).
  S3  superspace Q_- = d/dtheta^- - i thetabar^b d_{-b} on V_WZ:  delta V_{+cdot} = -2 lambdabar_cdot  (= L_BV Q_- V_+).
  S4  int d^4theta Phibar Phi = dphibar dphi - i psibar sigmabar d psi - Fbar F   (L_mat at g = 0),
      O(g) of int d^4theta Phibar e^{-2gV} Phi = the gauge couplings, the two Yukawas (+i sqrt2 g psibar lambdabar phi,
      -i sqrt2 g phibar lambda psi) and -g D phibar phi of L_mat, with the SAME lambdabar as S1 and S3.
  S5  int d^2thetabar Wbar(Phibar) = -Fbar dWbar + 1/2 d^2Wbar psibar psibar  (L_pot), so S ⊃ +int d^2thetabar (Kbar + Wbar).
Abelian (single generator t = 1) at the order needed; plane waves, d_mu -> i (momentum).
"""
import itertools
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from grass import G, I, SQ2, SIG, SIGB, EPS_UP, EPS_DN, P, M, gsum   # noqa: E402

OUT = HERE / "out"
res, ok = {}, {}
TH = [G.gen(1), G.gen(2)]            # theta^+, theta^-
TB = [G.gen(3), G.gen(4)]            # thetabar^{+dot}, thetabar^{-dot}
THETAS = (1, 2, 3, 4)
nextgen = [10]


def newgen():
    nextgen[0] += 1
    return G.gen(nextgen[0])


def lower(up):
    return [gsum(EPS_DN[a, b] * up[b] for b in range(2)) for a in range(2)]


def upper(lo):
    return [gsum(EPS_UP[a, b] * lo[b] for b in range(2)) for a in range(2)]


TH_lo, TB_lo = lower(TH), lower(TB)
thth = gsum(TH[a] * TH_lo[a] for a in range(2))           # theta^a theta_a
tbtb = gsum(TB_lo[a] * TB[a] for a in range(2))           # thetabar_adot thetabar^adot
res["theta^a theta_a = -2 theta^+ theta^-, thetabar_a thetabar^a = +2 thetabar^+ thetabar^-"] = \
    (thth - TH[0] * TH[1] * (-2)).is_zero() and (tbtb - TB[0] * TB[1] * 2).is_zero()


def Dop(a, mom):          # D_a = d/dtheta^a + i sigma^mu_{a bdot} thetabar^bdot d_mu,  d_mu -> i mom_mu
    return lambda X: X.dl(1 + a) + gsum(TB[bd] * X * (-SIG[m][a, bd] * mom[m]) for bd in range(2) for m in range(4))


def Dbop(ad, mom):        # Dbar_adot = -d/dthetabar^adot - i theta^b sigma^mu_{b adot} d_mu
    return lambda X: -X.dl(3 + ad) + gsum(TH[b] * X * (SIG[m][b, ad] * mom[m]) for b in range(2) for m in range(4))


def Qop(a, mom):          # Q_a = d/dtheta^a - i sigma^mu_{a bdot} thetabar^bdot d_mu
    return lambda X: X.dl(1 + a) + gsum(TB[bd] * X * (SIG[m][a, bd] * mom[m]) for bd in range(2) for m in range(4))


def D2(mom, X):           # D^a D_a = eps^{ab} D_b D_a
    return gsum(Dop(b, mom)(Dop(a, mom)(X)) * EPS_UP[a, b] for a in range(2) for b in range(2))


def Db2(mom, X):          # Dbar_adot Dbar^adot = Dbar_adot eps^{adot bdot} Dbar_bdot
    return gsum(Dbop(ad, mom)(Dbop(bd, mom)(X)) * EPS_UP[ad, bd] for ad in range(2) for bd in range(2))


def theta_part(X, keep):
    """part of X whose theta-content is exactly `keep` (tuple of theta generator ids, sorted); theta's factored left"""
    out = {}
    for k, v in X.t.items():
        th = tuple(x for x in k if x in THETAS)
        if th == tuple(sorted(keep)):
            rest = tuple(x for x in k if x not in THETAS)
            # sign to move the theta's to the front
            seq, s = list(k), 1
            target = list(th) + list(rest)
            for i, t in enumerate(target):
                j = seq.index(t)
                s *= (-1) ** (j - i)
                seq.insert(i, seq.pop(j))
            out[rest] = sp.expand(out.get(rest, 0) + s * v)
    return G(out)


def berezin_tb(X):        # int d^2thetabar at theta = 0: int (thetabar_a thetabar^a) = 1 -> thetabar^+ thetabar^- -> 1/2
    return theta_part(X, (3, 4)) * sp.Rational(1, 2)


def berezin_th(X):        # int d^2theta at thetabar = 0: int (theta^a theta_a) = 1 -> theta^+ theta^- -> -1/2
    return theta_part(X, (1, 2)) * sp.Rational(-1, 2)


def expo(X):              # exp of an even nilpotent element built from theta thetabar (X^3 = 0)
    return G.num(1) + X + X * X * sp.Rational(1, 2)


# ------------------------------------------------------------------ vector superfield V_WZ (momentum l)
lmom = sp.symbols("l0:4")
Vm = sp.symbols("V0:4")
Dfld = sp.Symbol("D")
lam = [newgen(), newgen()]                 # lambda_a (lower)
lamb = [newgen(), newgen()]                # lambdabar_adot (lower)
lam_up, lamb_up = upper(lam), upper(lamb)
th_lam = gsum(TH[a] * lam[a] for a in range(2))
tb_lamb = gsum(TB_lo[a] * lamb_up[a] for a in range(2))
thsigtb = [gsum(TH[a] * TB[bd] * SIG[m][a, bd] for a in range(2) for bd in range(2)) for m in range(4)]
VWZ = gsum(thsigtb[m] * Vm[m] for m in range(4)) - tbtb * th_lam + thth * tb_lamb + thth * tbtb * (-Dfld / 2)

# S1
Wb = [D2(lmom, Dbop(ad, lmom)(VWZ)) * sp.Rational(-1, 4) for ad in range(2)]
W = [Db2(lmom, Dop(a, lmom)(VWZ)) * sp.Rational(1, 4) for a in range(2)]
S1 = {}
S1["Wbar_adot| = lambdabar_adot"] = all((theta_part(Wb[ad], ()) - lamb[ad]).is_zero() for ad in range(2))
S1["W_a| = lambda_a"] = all((theta_part(W[a], ()) - lam[a]).is_zero() for a in range(2))
# thetabar component at theta = 0: thetabar^bdot X_{bdot adot};  expected -thetabar_adot D + (terms linear in l.V)
for ad in range(2):
    comp = {bd: sp.expand(theta_part(Wb[ad], (3 + bd,)).coeff(())) for bd in range(2)}
    Dpart = {bd: comp[bd].coeff(Dfld) for bd in range(2)}
    # -thetabar_adot D = -eps_{adot bdot} thetabar^bdot D
    S1[f"Wbar_{ad}: D-part of the thetabar component = -thetabar_adot D"] = all(
        sp.simplify(Dpart[bd] - (-EPS_DN[ad, bd])) == 0 for bd in range(2))
    S1[f"Wbar_{ad}: rest of the thetabar component is built from l.V only"] = all(
        sp.simplify(comp[bd] - Dpart[bd] * Dfld).free_symbols <= set(lmom) | set(Vm) for bd in range(2))
res["S1 gaugino superfields"] = S1

# S2: Kbar = -1/4 Wbar_adot Wbar^adot (same plane wave in both factors; algebraic content only)
Wb_up = upper(Wb)
Kb = gsum(Wb[ad] * Wb_up[ad] for ad in range(2)) * sp.Rational(-1, 4)
K = gsum(upper(W)[a] * W[a] for a in range(2)) * sp.Rational(-1, 4)
lbl = gsum(lamb[ad] * lamb_up[ad] for ad in range(2))
S2 = {"Kbar| = -1/4 lambdabar_adot lambdabar^adot": (theta_part(Kb, ()) - lbl * sp.Rational(-1, 4)).is_zero()}
Kb_F = berezin_tb(Kb)        # int d^2thetabar Kbar at theta = 0
K_F = berezin_th(K)          # int d^2theta K at thetabar = 0
S2["int d^2thetabar Kbar: coefficient of D^2"] = str(sp.expand(Kb_F.coeff(())).coeff(Dfld, 2))
S2["int d^2theta K: coefficient of D^2"] = str(sp.expand(K_F.coeff(())).coeff(Dfld, 2))
S2["sum = -1/2 D^2 = D-term of L_vec (kappa = 1)"] = sp.simplify(
    sp.expand(Kb_F.coeff(())).coeff(Dfld, 2) + sp.expand(K_F.coeff(())).coeff(Dfld, 2) + sp.Rational(1, 2)) == 0
res["S2 gauge kinetic F-terms"] = S2

# S3: superspace Q_- on V_WZ, theta^+ thetabar^cdot component = delta V_{+cdot}
PSI3 = [newgen(), newgen()]
QmV = Qop(M, lmom)(VWZ)
S3 = {}
dV = {}
for cd in range(2):
    part = theta_part(QmV, (1, 3 + cd))       # coefficient of theta^+ thetabar^cdot (theta's in front)
    dV[cd] = part
    S3[f"delta V_(+,{cd}) = -2 lambdabar_{cd}"] = (part - lamb[cd] * (-2)).is_zero()
# BV s = xi^a Q_a is an odd derivation on components anticommuting with theta, thetabar:
# Phi ⊃ -i sqrt2 theta^b psi_b  =>  s Phi ⊃ +i sqrt2 theta^b s(psi_b);  theta theta thetabar terms are even.
QPhi = Qop(M, sp.symbols("k0:4"))(G.num(sp.Symbol("phi")) + gsum(TH[a] * PSI3[a] for a in range(2)) * (-I * SQ2)
                                   + thth * (-sp.Symbol("F")))
S3["superspace Q_- Phi| = -i sqrt2 psi_-  (= L_BV Q_- phi)"] = (theta_part(QPhi, ()) - PSI3[M] * (-I * SQ2)).is_zero()
S3["theta^+ component of Q_- Phi = i sqrt2 s(psi_+) with s psi_+ = +i sqrt2 F (= L_BV Q_- psi_+)"] = \
    (theta_part(QPhi, (1,)) - G.num(I * SQ2 * I * SQ2 * sp.Symbol("F"))).is_zero()
res["S3 superspace Q_- on V_WZ and Phi"] = S3

# ------------------------------------------------------------------ S4: matter
kmom = sp.symbols("k0:4")      # Phi
pmom = sp.symbols("p0:4")      # Phibar
phi, F, phib, Fb = sp.symbols("phi F phibar Fbar")
psi = [newgen(), newgen()]     # psi_a
psib = [newgen(), newgen()]    # psibar_adot (lower)
psib_up = upper(psib)
kth = gsum(thsigtb[m] * kmom[m] for m in range(4))
pth = gsum(thsigtb[m] * pmom[m] for m in range(4))
# Phi(y) = [phi - i sqrt2 theta psi - theta theta F] e^{iky},  e^{ik.(i theta sigma thetabar)} = exp(-k.theta sigma thetabar)
Phi = expo(-kth) * (G.num(phi) + gsum(TH[a] * psi[a] for a in range(2)) * (-I * SQ2) + thth * (-F))
# Phibar(ybar) = [phibar - i sqrt2 thetabar_a psibar^a - thetabar thetabar Fbar] e^{ip ybar}, ybar = x - i theta sigma thetabar
Phib = expo(pth) * (G.num(phib) + gsum(TB_lo[a] * psib_up[a] for a in range(2)) * (-I * SQ2) + tbtb * (-Fb))


def d4theta(X):           # int d^4theta := - int d^2theta d^2thetabar ; theta^+theta^-thetabar^+thetabar^- -> -(-1/2)(1/2) = 1/4
    return theta_part(X, (1, 2, 3, 4)) * sp.Rational(1, 4)


S4 = {}
L0 = d4theta(Phib * Phi)
sub0 = {kmom[m]: -pmom[m] for m in range(4)}
L0 = L0.apply(lambda e: e.subs(sub0))
pp = sum(x * x for x in pmom)
# expected: dphibar.dphi -> (i p)(i k) = p^2 ; -i psibar_adot sigmabar^{mu adot b} (i k_mu) psi_b = -psibar sigmabar.p psi ; -Fbar F
exp0 = G.num(pp * phib * phi - Fb * F) + gsum(psib[ad] * psi[b] * (-SIGB[m][ad, b] * pmom[m])
                                             for m in range(4) for ad in range(2) for b in range(2))
S4["int d^4theta Phibar Phi = dphibar dphi - i psibar sigmabar d psi - Fbar F (L_mat, g=0)"] = (L0 - exp0).is_zero()
gg = sp.Symbol("g")
L1 = d4theta(Phib * VWZ * Phi * (-2 * gg))
sub1 = {kmom[m]: -pmom[m] - lmom[m] for m in range(4)}
L1 = L1.apply(lambda e: e.subs(sub1))
km = [-pmom[m] - lmom[m] for m in range(4)]
# expected O(g) part of L_mat (t = 1):  (i p_mu)(i g V_mu) phibar phi + (-i g V_mu)(i k_mu) phibar phi
#   + g psibar sigmabar^mu V_mu psi - i sqrt2 g phibar lambda^a psi_a + i sqrt2 g psibar_adot lambdabar^adot phi - g D phibar phi
exp1 = G.num(sum((I * pmom[m]) * (I * gg * Vm[m]) + (-I * gg * Vm[m]) * (I * km[m]) for m in range(4)) * phib * phi
             - gg * Dfld * phib * phi) \
    + gsum(psib[ad] * psi[b] * (gg * SIGB[m][ad, b] * Vm[m]) for m in range(4) for ad in range(2) for b in range(2)) \
    + gsum(lam_up[a] * psi[a] * (-I * SQ2 * gg * phib) for a in range(2)) \
    + gsum(psib[ad] * lamb_up[ad] * (I * SQ2 * gg * phi) for ad in range(2))
diff1 = L1 - exp1
S4["O(g) of int d^4theta Phibar e^{-2gV} Phi = gauge couplings + Yukawas + D-coupling of L_mat"] = diff1.is_zero()
if not diff1.is_zero():
    S4["residual"] = str(diff1)
res["S4 matter D-term"] = S4

# ------------------------------------------------------------------ S5: antichiral superpotential (theta = 0)
a1, mm, yy = sp.symbols("a m y")
Phib0 = G.num(phib) + gsum(TB_lo[a] * psib_up[a] for a in range(2)) * (-I * SQ2) + tbtb * (-Fb)
Wbar = Phib0 * a1 + Phib0 * Phib0 * (mm / 2) + Phib0 * Phib0 * Phib0 * (yy / 6)
LW = berezin_tb(Wbar)
dW = a1 + mm * phib + yy * phib**2 / 2
d2W = mm + yy * phib
psibpsib = gsum(psib[ad] * psib_up[ad] for ad in range(2))
expW = G.num(-Fb * dW) + psibpsib * (d2W / 2)
res["S5 int d^2thetabar Wbar(Phibar) = -Fbar dWbar + 1/2 d^2Wbar psibar_adot psibar^adot (L_pot)"] = (LW - expW).is_zero()

ok = {"S1": all(v for v in S1.values() if isinstance(v, bool)),
      "S2": S2["Kbar| = -1/4 lambdabar_adot lambdabar^adot"] and S2["sum = -1/2 D^2 = D-term of L_vec (kappa = 1)"],
      "S3": all(S3.values()), "S4": all(v for v in S4.values() if isinstance(v, bool)),
      "S5": res["S5 int d^2thetabar Wbar(Phibar) = -Fbar dWbar + 1/2 d^2Wbar psibar_adot psibar^adot (L_pot)"]}
res["all gates"] = ok
print(json.dumps(res, indent=1, default=str))
(OUT / "superspace_chain.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
assert all(ok.values()), ok
