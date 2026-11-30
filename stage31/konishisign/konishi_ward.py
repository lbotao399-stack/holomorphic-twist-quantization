#!/usr/bin/env python3
"""Stage 31 / konishisign: the sign of the one-loop Konishi coefficient in the article's conventions,
computed directly from the printed component action with Boltzmann weight exp(-S/hbar).

Inputs (article_rewrite, ch05 def:n1-bv-action, Appendix A), nothing else:
  L_mat  = (nabla phibar)(nabla phi) - i psibar sigmabar^mu nabla_mu psi - Fbar F
           - i sqrt2 g phibar t lambda psi + i sqrt2 g psibar_adot t lambdabar^adot phi - g D phibar t phi
  L_vec  = 1/4 kappa f f - i kappa lambdabar sigmabar nabla lambda - 1/2 kappa D D
  L_pot  = ... - Fbar dWbar + ...           (so F = -dWbar on shell)
  L_BV   : Q_xi V_mu = -xi sigma_mu lambdabar,  Q_xi psi_a = -i sqrt2 xi_a F,  Q_xi phi = -i sqrt2 xi psi,
           Q_xi psibar = sqrt2 xi sigma nabla phibar,  Q_xi D = -i xi sigma nabla lambdabar,
           Q_xi Fbar = -sqrt2 xi sigma nabla psibar - 2 g xi lambda phibar,  Q_xi phibar = Q_xi lambdabar = Q_xi F = 0;
           BRST: s phibar = i g c phibar t,  s psi = -i g c t psi;  xi_0^a = delta^a_-  (xi^- = 1, xi_+ = -1).
Sections
  A  spinor identities of Appendix A
  B  propagators of exp(-S/hbar) and the free SUSY Ward identity
  C  Q_- invariance of the printed action in the three sectors that fix the anomaly's inputs
  D  the anomaly: Q_- acting on a gauge-invariant regularization of phibar psi_+ (three regularizations)
  E  the article's BV rule (eq:s1-master-workflow) on the four standard-gauge triangles: the Schwinger integrals
  F  physical validation of the same Feynman rules: one-loop Z_phi < 1 from the gaugino-matter Yukawa loop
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
OUT.mkdir(exist_ok=True)
res = {}
g, hbar, T = sp.symbols("g hbar T", positive=True)     # T = tr_R(t t) on the single colour direction used
pi = sp.pi
ok = {}

# ======================================================================== A. spinor identities
eye4 = lambda m, n: 1 if m == n else 0
A = {}
A["sigmabar = (-i, -sigma_vec)"] = all(SIGB[0] == -I * sp.eye(2) and SIGB[k] == -SIG[k] for k in (1, 2, 3)) and \
    all(SIGB[k] == -SIG[k] for k in (1, 2, 3))
A["sigma sigmabar + sigma sigmabar = -2 delta"] = all(
    (SIG[m] * SIGB[n] + SIG[n] * SIGB[m]) == -2 * eye4(m, n) * sp.eye(2) for m in range(4) for n in range(4))
A["sigmabar sigma + sigmabar sigma = -2 delta"] = all(
    (SIGB[m] * SIG[n] + SIGB[n] * SIG[m]) == -2 * eye4(m, n) * sp.eye(2) for m in range(4) for n in range(4))
# (sigma^mu)_{a adot}(sigmabar_mu)^{bdot b} = -2 delta_a^b delta_adot^bdot
A["Fierz 1"] = all(sum(SIG[m][a, ad] * SIGB[m][bd, b] for m in range(4)) == -2 * eye4(a, b) * eye4(ad, bd)
                   for a, ad, b, bd in itertools.product(range(2), repeat=4))
# (sigma^mu)_{a adot}(sigma_mu)_{b bdot} = -2 eps_{ab} eps_{adot bdot}
A["Fierz 2"] = all(sum(SIG[m][a, ad] * SIG[m][b, bd] for m in range(4)) == -2 * EPS_DN[a, b] * EPS_DN[ad, bd]
                   for a, ad, b, bd in itertools.product(range(2), repeat=4))
res["A spinor identities"] = A
ok["A"] = all(A.values())

# ======================================================================== B. propagators
k = sp.symbols("k0:4", real=True)
k2 = sum(x * x for x in k)
slash = lambda mats, v: sum((mats[m] * v[m] for m in range(4)), sp.zeros(2))
# S_psi = int psibar_adot (-i sigmabar^{mu adot b} d_mu) psi_b ; Fourier X(x) = int_k e^{ikx} X(k): d -> i k
Mk = slash(SIGB, k) * (-I) * I                      # M^{adot b}(k) = sigmabar.k
Gk = -slash(SIG, k) / k2                             # claimed G_{b adot}(k) = <psi_b psibar_adot>(k)/hbar
fk = 1 / k2                                          # <phi phibar>(k)/hbar from S = int dphibar dphi
B = {"M(k) G(k) = 1 (G = Gaussian contraction <psi psibar>/hbar of exp(-S/hbar))":
     sp.simplify(Mk * Gk - sp.eye(2)) == sp.zeros(2)}
# SUSY Ward identity <Q_-(phi(x) psibar_adot(y))> = 0 with Q_- phi = -i sqrt2 psi_-, Q_- psibar_adot =
# sqrt2 (sigma^mu)_{- adot} d_mu phibar:  -i sqrt2 G_{- adot}(k) + sqrt2 sigma^mu_{- adot} (-i k_mu) f(k) = 0
B["free SUSY Ward identity relates G to f with these signs"] = all(
    sp.simplify(-I * SQ2 * Gk[M, ad] + SQ2 * sum(SIG[m][M, ad] * (-I * k[m]) for m in range(4)) * fk) == 0
    for ad in range(2))
# position space: f(x) = 1/(4 pi^2 x^2), conv(x) := int_w G(x-w) f(w) = FT of G f = -sigma.k/k^4
# int_k e^{ikx} k_nu/k^4 = -i d_nu [-(1/16pi^2) log x^2] = (i/8pi^2) x_nu/x^2  ->  conv(x) = -(i/8pi^2) sigma.x/x^2
r = sp.symbols("r", positive=True)
lap4 = lambda h: sp.diff(h, r, 2) + 3 / r * sp.diff(h, r)          # radial 4d Laplacian
B["-Lap[-(1/16pi^2) log x^2] = 1/(4pi^2 x^2) = FT^{-1}(1/k^2)"] = sp.simplify(
    -lap4(-sp.log(r**2) / (16 * pi**2)) - 1 / (4 * pi**2 * r**2)) == 0
# heat-kernel average used in D2: <1/w^2>_eps = int d^4w (4 pi eps)^-2 e^{-w^2/4eps}/w^2 = 1/(4 eps), hence
# e^{eps d^2} d_mu (w_nu/w^2)|_0 = <delta_{mu nu}/w^2 - 2 w_mu w_nu/w^4> = delta_{mu nu}/(8 eps)
ee = sp.Symbol("epsilon", positive=True)
B["<1/w^2> under the heat kernel K_eps = 1/(4 eps)"] = sp.simplify(
    2 * pi**2 * sp.integrate(r**3 * sp.exp(-r**2 / (4 * ee)) / ((4 * pi * ee)**2 * r**2), (r, 0, sp.oo)) - 1 / (4 * ee)) == 0
res["B propagators"] = B
ok["B"] = all(B.values())

# ======================================================================== C. Q_- invariance of the printed action
# Even variation delta = eps Q_- (eps an odd constant, generator 0): an even derivation, no Koszul signs.
# Plane waves for derivatives; a total derivative vanishes at zero total momentum.
EPSG = 0


def gens(names, start):
    return {nm: G.gen(start + j) for j, nm in enumerate(names)}


C = {}
# --- (a) psibar lambdabar psi sector: gauge coupling of psi (delta V) + Yukawa (delta phi)
gn = gens(["pb0", "pb1", "lb0", "lb1", "ps0", "ps1"], 1)
pb = [gn["pb0"], gn["pb1"]]                  # psibar_{adot}  (lower)
lbu = [gn["lb0"], gn["lb1"]]                 # lambdabar^{adot} (upper)
ps = [gn["ps0"], gn["ps1"]]                  # psi_b (lower)
eps = G.gen(EPSG)
QV = [gsum(-SIG[m][M, cd] * lbu[cd] for cd in range(2)) for m in range(4)]    # Q_- V_mu  (odd)
# -i psibar sigmabar^mu (i g V_mu) psi  ->  vary V:  (+g) psibar sigmabar^mu (delta V_mu) psi
var_gauge = gsum(pb[ad] * (eps * QV[m]) * ps[b] * (g * SIGB[m][ad, b])
                 for m in range(4) for ad in range(2) for b in range(2))
# + i sqrt2 g psibar_adot lambdabar^adot phi  ->  vary phi: delta phi = eps(-i sqrt2 psi_-)
var_yuk = gsum(pb[ad] * lbu[ad] * (eps * ps[M]) * (I * SQ2 * g * (-I * SQ2)) for ad in range(2))
C["(a) psibar lambdabar psi:  delta(gauge coupling) + delta(Yukawa) = 0"] = (var_gauge + var_yuk).is_zero()
C["(a) negative control: Yukawa with -i sqrt2 g fails"] = not (var_gauge - var_yuk).is_zero()

# --- (b) phibar lambdabar phi sector (one derivative): scalar gauge coupling (delta V), Yukawa (delta psibar),
#         D coupling (delta D).  Plane waves phibar ~ e^{ipx}, phi ~ e^{iqx}, lambdabar ~ e^{ilx}, l = -p-q.
pv = sp.symbols("p0:4", real=True)
qv = sp.symbols("q0:4", real=True)
lv = [-pv[m] - qv[m] for m in range(4)]
phib, phi = sp.symbols("phibar phi")
# (nabla phibar)(nabla phi): cross terms  (d phibar)(i g V phi) + (-i g V phibar)(d phi)
#   vary V:  i g (i p_mu) phibar dV_mu phi - i g dV_mu phibar (i q_mu) phi
var_sc = gsum(eps * QV[m] * (I * g * (I * pv[m]) * phib * phi - I * g * phib * (I * qv[m]) * phi) for m in range(4))
# Yukawa i sqrt2 g psibar_adot lambdabar^adot phi, delta psibar_adot = eps sqrt2 sigma^mu_{- adot} d_mu phibar
var_yb = gsum((eps * (SQ2 * SIG[m][M, ad] * I * pv[m] * phib)) * lbu[ad] * (I * SQ2 * g * phi)
              for m in range(4) for ad in range(2))
# -g D phibar phi, delta D = eps(-i sigma^mu_{- cdot} d_mu lambdabar^cdot)
var_D = gsum(eps * lbu[cd] * (-I * SIG[m][M, cd] * I * lv[m]) * (-g * phib * phi) for m in range(4) for cd in range(2))
C["(b) phibar lambdabar phi:  delta(scalar coupling) + delta(Yukawa) + delta(D coupling) = 0"] = \
    (var_sc + var_yb + var_D).is_zero()
C["(b) negative control: without the D term it fails"] = not (var_sc + var_yb).is_zero()

# --- (c) psibar F sector: fermion kinetic (delta psi_a = eps(-i sqrt2 xi_a F)) and -Fbar F (delta Fbar)
#         psibar ~ e^{ipx}, F ~ e^{iqx}, q = -p.
Fs = sp.Symbol("F")
xi_lo = [-1, 0]                                     # xi_{0,a}: xi_+ = -1, xi_- = 0
xi_up = [0, 1]                                      # xi_0^a
# -i psibar_adot sigmabar^{mu adot b} d_mu psi_b,  vary psi_b = eps(-i sqrt2 xi_b F),  d -> i q = -i p
var_kin = gsum(pb[ad] * eps * G.num(-I * SIGB[m][ad, b] * (-I * pv[m]) * (-I * SQ2 * xi_lo[b]) * Fs)
               for m in range(4) for ad in range(2) for b in range(2))
# -Fbar F, delta Fbar = eps(-sqrt2 xi^b sigma^mu_{b adot} d_mu psibar^adot), psibar^adot = eps^{adot bdot} psibar_bdot
pbu = [gsum(EPS_UP[ad, bd] * pb[bd] for bd in range(2)) for ad in range(2)]
var_F = gsum(eps * pbu[ad] * (-SQ2 * xi_up[b] * SIG[m][b, ad] * I * pv[m]) * (-Fs)
             for m in range(4) for ad in range(2) for b in range(2))
C["(c) psibar F:  delta(fermion kinetic) + delta(-Fbar F) = 0"] = (var_kin + var_F).is_zero()
C["(c) negative control: Q_- psi_+ = -i sqrt2 F fails"] = not (var_F - var_kin).is_zero()
res["C Q_- invariance of the printed action (sectors entering the anomaly)"] = C
ok["C"] = all(C.values())

# ======================================================================== D. the anomaly
# Generators: lambdabar^{+dot}, lambdabar^{-dot} (single colour direction, tr_R(t t) = T), ghost c.
LB = [G.gen(1), G.gen(2)]
CGH = G.gen(3)
LBlow = [gsum(EPS_DN[cd, dd] * LB[dd] for dd in range(2)) for cd in range(2)]       # lambdabar_cdot
trLL = T * gsum(LBlow[cd] * LB[cd] for cd in range(2))                               # tr_R(lbar_cdot lbar^cdot)
D = {"tr_R(lbar_cdot lbar^cdot) on one colour direction": str(trLL)}


def perm_sign(order, target):
    """sign of the permutation taking the odd items of `order` to the order of `target`"""
    a = [x for x in order]
    s = 1
    for i, t in enumerate(target):
        j = a.index(t)
        s *= (-1) ** (j - i)
        a.insert(i, a.pop(j))
    return s


def anomaly(weight=-1):
    """weight = -1: exp(-S/hbar) (vertex -S_int/hbar, propagators +hbar G, +hbar f);
       weight = +1: exp(+S/hbar) (vertex +S_int/hbar, propagators -hbar G, -hbar f)."""
    vtx = weight / hbar                    # factor multiplying S_int in the expansion of the weight
    pg = -weight                           # propagator sign
    rv = sp.symbols("x0:4", real=True)     # r = y - x (phibar at y, psi_+ at x)
    rr = sum(z * z for z in rv)
    # ---- D1: gauge-covariant point splitting, O(r) = phibar_I(y) U(y,x)^I_K psi_+^K(x), U = 1 - i g r.V t
    #      Q_- U = -i g r^mu (Q_- V_mu) t = +i g r^mu sigma_{mu,-cdot} lbar^cdot t
    # operator piece  [phibar(y) e, lbar1 o, psi(x) o] ; vertex S_int piece [psibar(w) o, lbar2 o, phi(w) e]
    sgn = perm_sign(["lb1", "psi", "psib", "lb2"], ["psi", "psib", "lb1", "lb2"])
    # contractions: <psi_+(x) psibar_adot(w)> = pg hbar G_{+adot}(x-w);  <phi(w) phibar(y)> = pg hbar f(w-y)
    # int_w G(x-w) f(w-y) = conv(x-y) = -(i/8pi^2) sigma.(x-y)/(x-y)^2 = +(i/8pi^2) sigma.r/r^2
    conv = [(I / (8 * pi**2)) * sum(SIG[n][P, ad] * rv[n] for n in range(4)) / rr for ad in range(2)]
    d1 = gsum(LB[cd] * LB[ad] * (sgn * (I * g * sum(rv[m] * SIG[m][M, cd] for m in range(4)))
                                  * (vtx * I * SQ2 * g) * (pg * hbar) ** 2 * T * conv[ad])
              for cd in range(2) for ad in range(2))
    # ---- D2: covariant heat-kernel smearing O_eps = phibar(x) [e^{eps nabla^2} psi_+](x)
    #      Q_- e^{eps nabla^2} = 2 i g eps (Q_- V_mu) t d_mu e^{eps d^2} + ...  (constant lbar)
    #      <[d_mu e^{eps d^2} psi_+](x) ...phibar(x)> uses e^{eps d^2} d_mu (w_nu/w^2)|_0 = delta_{mu nu}/(8 eps)
    epsr = sp.Symbol("epsilon", positive=True)
    smear = [[0 for _ in range(4)] for _ in range(2)]
    # conv as a function of w = x_psi - x_phibar: -(i/8pi^2) sigma^nu w_nu / w^2; smeared derivative at 0:
    for ad in range(2):
        for m in range(4):
            smear[ad][m] = -(I / (8 * pi**2)) * SIG[m][P, ad] / (8 * epsr)
    d2 = gsum(LB[cd] * LB[ad] * (sgn * (2 * I * g * epsr * (-SIG[m][M, cd])) * (vtx * I * SQ2 * g)
                                  * (pg * hbar) ** 2 * T * smear[ad][m])
              for cd in range(2) for ad in range(2) for m in range(4))
    # ---- D3: non-covariant point splitting phibar(y) psi_+(x): (s_BRST + Q_-) gives i g (c(y)-c(x)) phibar t psi
    #      = i g r^mu (d_mu c) phibar t psi ; average over directions r^mu r^nu -> delta r^2/4
    sgn3 = perm_sign(["dc", "psi", "psib", "lb2"], ["psi", "psib", "dc", "lb2"])
    dcv = sp.symbols("dc0:4")                     # d_mu c as an odd object: coefficient * CGH
    d3 = gsum(CGH * LB[ad] * (sgn3 * I * g * rv[m] * dcv[m] * (vtx * I * SQ2 * g) * (pg * hbar) ** 2 * T * conv[ad])
              for m in range(4) for ad in range(2))
    return rv, rr, d1, d2, d3, dcv


for label, w in (("exp(-S/hbar)", -1), ("exp(+S/hbar) [negative control]", +1)):
    rv, rr, d1, d2, d3, dcv = anomaly(w)
    # D1: ratio to tr_R(lbar lbar), for a generic direction r (no averaging needed)
    key = (1, 2)
    ratio1 = sp.simplify(d1.coeff(key) / trLL.coeff(key))
    rest1 = (d1 - trLL * ratio1).is_zero()
    ratio2 = sp.simplify(d2.coeff(key) / trLL.coeff(key))
    # D3: average the direction, then compare with tr_R((d_{+adot} c) lbar^adot) = T (sigma^mu)_{+adot} d_mu c lbar^adot
    # direction average: replace r_m r_n by delta_mn rr/4
    def avg_dir(expr):
        e = sp.expand(sp.cancel(sp.together(expr) * rr))
        out = 0
        for m in range(4):
            for n in range(4):
                c = e.coeff(rv[m], 1).coeff(rv[n], 1) if m != n else e.coeff(rv[m], 2)
                if m == n:
                    out += c * rr / 4
        return sp.simplify(out / rr)
    d3a = G({kk: avg_dir(v) for kk, v in d3.t.items()})
    target3 = gsum(CGH * LB[ad] * (T * sum(SIG[m][P, ad] * dcv[m] for m in range(4))) for ad in range(2))
    k3 = next(iter(target3.t))
    ratio3 = sp.simplify(d3a.coeff(k3) / target3.coeff(k3))
    rest3 = (d3a - target3 * ratio3).is_zero()
    D[label] = {
        "D1 covariant point splitting: Q_- O(r) -> [coefficient] x tr_R(lbar_cdot lbar^cdot)": str(ratio1),
        "D1 direction independent (exact for every r, no averaging)": bool(rest1 and not ratio1.has(*rv)),
        "D2 covariant heat-kernel smearing: coefficient": str(ratio2),
        "D3 non-covariant point splitting, direction-averaged: (s+Q_-) O -> [coefficient] x tr_R((d_{+adot}c) lbar^adot)":
            str(ratio3),
        "D3 pure (d_+ c) lbar structure after averaging": bool(rest3),
        "D3 after soldering d_+ c -> 2 lbar  (s_0 V_+ = d_+ c - 2 lbar):": str(sp.simplify(2 * ratio3)),
    }
    if w == -1:
        target = I * SQ2 * g**2 * hbar / (16 * pi**2)
        ok["D"] = (sp.simplify(ratio1 - target) == 0 and sp.simplify(ratio2 - target) == 0
                   and sp.simplify(ratio3 - target / 2) == 0 and rest1 and rest3)
        D["printed (ch06 prop:konishi, ch08 eq:konishi-norm): hbar s_1 = + i sqrt2 hbar g^2/16pi^2 tr_R(lbar lbar)"] = \
            ok["D"]
res["D anomaly from the Ward identity of Q_- (no BV machinery)"] = D

# ======================================================================== E. BV rule, standard gauge
# Integrands derived in README section 3 (exp(-S/hbar), cut +{S_int,O}_Kcheck or -(1/hbar)(1/2){S,S}_Kcheck,
# vertex -S_int/hbar, lines hbar D, <psi_+ psibar> = +i k_+ D on the line oriented from psi_+ to psibar):
#   s_1 O = C [ -W(k2; cut 1) - W(k3; cut 1) + W(k1; cut 2) + W(k3; cut 2) ],  C = i sqrt2 g^2 tr_R(t_A t_B) c^A lbar^B
# with W(k_i; cut m) = int d^4q/(2pi)^4 (k_i)_+ Kcheck(k_m) D(k_a) D(k_b), routing k = (q, q-p1, q-p1-p2).
t1, t2, t3, u, v = sp.symbols("tau1 tau2 tau3 u v", positive=True)
p1, p2 = sp.symbols("p1 p2")              # stand for (p1)_{+adot}, (p2)_{+adot}


def kstar(tau):
    Tt = sum(tau)
    return {1: ((tau[1] + tau[2]) * p1 + tau[2] * p2) / Tt,
            2: (-tau[0] * p1 + tau[2] * p2) / Tt,
            3: (-tau[0] * p1 - (tau[0] + tau[1]) * p2) / Tt}


def weight(i, m):
    """16 pi^2 W(k_i; cut m) as eps -> 0: coefficients of p1, p2.  tau_m in {eps, 0}, others eps*(u, v) on [1, oo)."""
    others = [j for j in (1, 2, 3) if j != m]
    out = {}
    for pp in (p1, p2):
        tot = 0
        for tm, sgn in ((1, +1), (0, -1)):
            tau = [None, None, None]
            tau[m - 1] = tm
            tau[others[0] - 1], tau[others[1] - 1] = u, v
            num = sp.expand(kstar(tau)[i] * sp.Integer(1)).coeff(pp)
            integrand = sp.cancel(num / sum(tau) ** 2)          # Gaussian: 1/(16 pi^2 T^2); eps scales out
            tot += sgn * integrand
        inner = sp.integrate(sp.apart(sp.cancel(tot), v), (v, 1, sp.oo))
        out[str(pp)] = sp.nsimplify(sp.simplify(sp.integrate(sp.simplify(inner), (u, 1, sp.oo))))
    return out


E = {}
W = {(i, m): weight(i, m) for (i, m) in ((2, 1), (3, 1), (1, 2), (3, 2))}
E["16pi^2 W(k_i; cut m), coefficients of (p1)_+, (p2)_+"] = {f"W(k{i};cut {m})": w for (i, m), w in W.items()}
tot = {pp: sp.simplify(-sp.sympify(W[(2, 1)][pp]) - sp.sympify(W[(3, 1)][pp]) + sp.sympify(W[(1, 2)][pp])
                       + sp.sympify(W[(3, 2)][pp])) for pp in ("p1", "p2")}
E["sum (units i sqrt2 g^2/16pi^2 tr c lbar): coefficient of (p1)_+ c lbar = d_+c lbar, of (p2)_+ = c d_+lbar"] = \
    {kk: str(vv) for kk, vv in tot.items()}
E["s_1 O_Kon (standard gauge) = + i sqrt2 g^2/32pi^2 tr_R((d_+ c) lbar)  (printed sign)"] = \
    sp.simplify(tot["p1"] - sp.Rational(1, 2)) == 0 and sp.simplify(tot["p2"]) == 0
res["E article BV rule, standard-gauge triangles"] = E
ok["E"] = E["s_1 O_Kon (standard gauge) = + i sqrt2 g^2/32pi^2 tr_R((d_+ c) lbar)  (printed sign)"]

# ======================================================================== F. physical validation: Z_phi < 1
# Gamma = S - (1/2hbar)<S_int^2>_c + ...  (exp(-Gamma/hbar) = <exp(-S/hbar)>_1PI).  phibar phi term from
# Y1 = i sqrt2 g psibar t lbar phi, Y2 = -i sqrt2 g phibar t lambda psi:  -(1/hbar) <Y1 Y2>.
# <psibar_adot(x) lbar^adot(x) lambda^b(y) psi_b(y)> = <lambda^b lbar^adot><psi_b psibar_adot>  (Wick sign below)
sgnF = perm_sign(["psib", "lbb", "lam", "psi"], ["lbb", "lam", "psib", "psi"])   # then <lbar lam> = -<lam lbar> etc.
# <lambda^b(y) lbar^adot(x)> = hbar kappa^{-1} eps^{bc} eps^{adot ddot} G_{c ddot}(y-x),  <psi_b(y) psibar_adot(x)> = hbar G_{b adot}
X = sp.simplify(sum(SIG[0][c, dd] * SIG[0][b, ad] * EPS_UP[b, c] * EPS_UP[ad, dd]
                    for b, c, ad, dd in itertools.product(range(2), repeat=4)))
Xmat = [[sp.simplify(sum(SIG[nn][c, dd] * SIG[rho][b, ad] * EPS_UP[b, c] * EPS_UP[ad, dd]
                         for b, c, ad, dd in itertools.product(range(2), repeat=4))) for rho in range(4)] for nn in range(4)]
F = {"sum_{b c adot ddot} sigma^nu_{c ddot} sigma^rho_{b adot} eps^{bc} eps^{adot ddot} = X delta^{nu rho}, X": str(X),
     "proportional to delta": all(Xmat[a][b] == (X if a == b else 0) for a in range(4) for b in range(4))}
# G(x) = i sigma.d f, f = 1/(4pi^2 x^2): G G term = i^2 (d f)^2 X = -X/(4 pi^4 x^6)
# Gamma ⊃ -(1/hbar)(i sqrt2 g)(-i sqrt2 g) C_2 hbar^2 * sgnF*(-1)*(-1) * [-X/(4pi^4 r^6)]  (two reversals <lbar lam>, <psib psi>)
cX = sp.simplify(-(1 / hbar) * (I * SQ2 * g) * (-I * SQ2 * g) * hbar**2 * sgnF * (-1) * (-1) * (-X) / (4 * pi**4))
# FT of 1/r^6 in 4d: (pi^2/8) p^2 log p^2 + local  ->  Gamma(p) ⊃ cX (pi^2/8) p^2 log p^2 per unit C_2
a_ = sp.Symbol("a")
ft = pi**2 * 2**(4 - 2 * a_) * sp.gamma(2 - a_) / sp.gamma(a_)
dl = sp.Symbol("delta")
ser = sp.series(ft.subs(a_, 3 - dl) * sp.exp(-dl * sp.Symbol("L")), dl, 0, 1).removeO()   # (p^2)^{1-delta} = p^2 e^{-delta L}
logcoef = sp.simplify(sp.expand(ser).coeff(sp.Symbol("L"), 1).subs(dl, 0))
coef_plogp = sp.simplify(cX * logcoef)
F["FT(1/r^6): coefficient of p^2 log p^2"] = str(logcoef)
F["Gamma_{phibar phi}(p) = p^2 + [coef] C_2 p^2 log p^2: coef"] = str(coef_plogp)
F["physical (Kallen-Lehmann: Gamma = p^2[1 + c log(Lambda^2/p^2)], c > 0, Z_phi < 1) requires coef < 0"] = \
    bool(sp.simplify(coef_plogp).subs({g: 1, hbar: 1}) < 0)
# exp(+S/hbar) = exp(-S/hbar') with hbar' = -hbar: the same coefficient at hbar -> -hbar
F["same coefficient with exp(+S/hbar) (hbar -> -hbar): Z_phi > 1, unphysical"] = str(coef_plogp.subs(hbar, -hbar))
res["F validation of the Feynman rules on a physical sign"] = F
ok["F"] = F["physical (Kallen-Lehmann: Gamma = p^2[1 + c log(Lambda^2/p^2)], c > 0, Z_phi < 1) requires coef < 0"] \
    and F["proportional to delta"]

res["all gates"] = ok
print(json.dumps(res, indent=1, default=str))
(OUT / "konishi_ward.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
assert all(ok.values()), ok
