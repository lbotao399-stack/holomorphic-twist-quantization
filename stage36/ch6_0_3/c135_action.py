#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- the literal Chapter 5 action (eqs. L-vec, L-mat, L-pot, L-bv-xi of
article_current/sec3_action_gauges.tex) in components, the operators of Chapter 5, and the propagators.

Contents
  * quadratic action S_free + S_susy (g = W = 0, xi = xi_0) and the 38 cubic interaction terms (colour stripped,
    with a symbolic colour tensor and the slot of every leg), transcribed term by term from the printed densities;
  * Q_BV + delta_susy DERIVED from the quadratic action by s x = {S_2, x}, and the printed eq:QBV-full / dsusy-full;
  * printed Q^GF_cov(sigma) (eq:QGF-t-explicit), iota (tab:components), pi (eq:pi-explicit), P_ac0 (eq:h0-chiral,
    eq:h0-vector); the composites Q_hol, Q_in, Q_out, Q_ac, Q_mid, Q_split and the families QGF_{t,0}, QGF_{1,t'};
  * the propagator of a gauge-fixing operator:  <Phi1(-k) Phi2(k)> = s(Phi1) w(Phi2) [QGF Phi1(-k)]_{conj Phi2} D(k)
    with s = -1 (even) / +1 (odd), w = {conj Phi2, Phi2} = +1 (field) / -1 (antifield); it reproduces the printed
    propagator table of Chapter 5 (checked in c135_checks.py) and is validated independently by the BV identity
    <(Q a) b> + (-1)^{|a|} <a (Q b)> = c w(a,b) k^2 D (c uniform).
Colour: kappa_AB = delta_AB (orthonormal basis), C^A_BC = C_ABC totally antisymmetric, (t_A)^J_I Hermitian.
"""
from c135_core import *  # noqa: F401,F403
from c135_core import Q2, Poly, ZERO, ONE, I_, R2, IR2, SIG, SIGBAR, EPS_UP, EPS_DN, SL, LETTERS, par, conj, \
    isfield, lc_add, lc_scale, lc_term, ksq, dmu, dbis, dbis_up, q2
from fractions import Fraction as Fr

HALF = Q2(Fr(1, 2))

# ----------------------------------------------------------------------------------------------------------------
# derivative vectors: list of 4 Q2 coefficients c^mu meaning sum_mu c^mu d_mu
# ----------------------------------------------------------------------------------------------------------------
def dv(mu):
    v = [ZERO] * 4
    v[mu] = ONE
    return v


def dv_bis(a, ad):
    """d_{a adot} = sigma^mu_{a adot} d_mu"""
    return [SIG[mu][a][ad] for mu in range(4)]


def dv_bis_up(a, ad):
    """d_a^{adot} = eps^{adot bdot} d_{a bdot}"""
    v = [ZERO] * 4
    for bd in range(2):
        e = EPS_UP[ad][bd]
        if not e.iszero():
            w = dv_bis(a, bd)
            v = [x + e * y for x, y in zip(v, w)]
    return v


class Term:
    """coef * prod_j D_j letter_j   (ordered), colour = (tensor, slots) with slots = factor indices"""
    __slots__ = ("coef", "letters", "derivs", "colour", "name")

    def __init__(self, coef, factors, colour=None, name=""):
        self.coef = q2(coef)
        self.letters = tuple(f[0] for f in factors)
        self.derivs = tuple(tuple(f[1]) if len(f) > 1 else () for f in factors)
        self.colour = colour
        self.name = name

    def momentum_factor(self, legmom):
        """prod over factors and their derivatives of (i c . l_leg); legmom: list of 4-vectors (lists of Poly)"""
        P = Poly.const(self.coef)
        for j, ds in enumerate(self.derivs):
            for c in ds:
                lin_ = Poly()
                for mu in range(4):
                    if not c[mu].iszero():
                        lin_ = lin_ + legmom[j][mu].scale(I_ * c[mu])
                P = P * lin_
        return P


def raise_spin(name_base, a, kind="undot"):
    """components of psi^a = eps^{ab} psi_b  ->  list of (coef, letter)"""
    out = []
    for b in range(2):
        e = EPS_UP[a][b]
        if not e.iszero():
            out.append((e, f"{name_base}{SPIN[b]}"))
    return out


# ----------------------------------------------------------------------------------------------------------------
# quadratic action  S_free + S_susy  (g = W = 0, xi^a = delta^a_-, xi_+ = -1, xi_- = 0)
# ----------------------------------------------------------------------------------------------------------------
def quadratic_terms():
    T = []
    # 1/4 f f  =  1/2 (d_mu V_nu d_mu V_nu - d_mu V_nu d_nu V_mu)
    for mu in range(4):
        for nu in range(4):
            T.append(Term(HALF, [(f"V{nu}", [dv(mu)]), (f"V{nu}", [dv(mu)])], name="ff"))
            T.append(Term(-HALF, [(f"V{nu}", [dv(mu)]), (f"V{mu}", [dv(nu)])], name="ff"))
    # -i lambdabar_adot sigmabar^{mu adot b} d_mu lambda_b ;  -i psibar sigmabar d psi
    for mu in range(4):
        for ad in range(2):
            for b in range(2):
                c = SIGBAR[mu][ad][b]
                if c.iszero():
                    continue
                T.append(Term(-I_ * c, [(f"lb{SPIN[ad]}",), (f"lam{SPIN[b]}", [dv(mu)])], name="lbdl"))
                T.append(Term(-I_ * c, [(f"psib{SPIN[ad]}",), (f"psi{SPIN[b]}", [dv(mu)])], name="psbdps"))
    T.append(Term(-HALF, [("D",), ("D",)], name="DD"))
    for mu in range(4):
        T.append(Term(ONE, [("phib", [dv(mu)]), ("phi", [dv(mu)])], name="dphibdphi"))
    T.append(Term(-ONE, [("Fb",), ("F",)], name="FbF"))
    # BV free: -(d_mu c) V^{mu dd} + B' c'^dd
    for mu in range(4):
        T.append(Term(-ONE, [("c", [dv(mu)]), (f"V{mu}d",)], name="dcVd"))
    T.append(Term(ONE, [("Bp",), ("cpd",)], name="Bpcpd"))
    # ---- susy (xi) terms ----
    # - xi^a sigma_{mu a cdot} lambdabar^cdot V^{mu dd} = - sigma^mu_{- cdot} eps^{cdot ddot} lambdabar_ddot V^{mu dd}
    for mu in range(4):
        for cd in range(2):
            for dd in range(2):
                c = SIG[mu][1][cd] * EPS_UP[cd][dd]
                if not c.iszero():
                    T.append(Term(-c, [(f"lb{SPIN[dd]}",), (f"V{mu}d",)], name="susy_lbVd"))
    # -(S_L^{mu nu})_a^c xi_c f_{mu nu} lambda^{dd a} = + (S_L^{mu nu})_a^+ (d_mu V_nu - d_nu V_mu) lambda^{dd a}
    for a in range(2):
        for mu in range(4):
            for nu in range(4):
                c = SL(mu, nu, a, 0)
                if c.iszero():
                    continue
                T.append(Term(c, [(f"V{nu}", [dv(mu)]), (f"lam{SPIN[a]}d",)], name="susy_fld"))
                T.append(Term(-c, [(f"V{mu}", [dv(nu)]), (f"lam{SPIN[a]}d",)], name="susy_fld"))
    # xi_a D lambda^{dd a} = - D lambda^{dd +}
    T.append(Term(-ONE, [("D",), ("lam+d",)], name="susy_Dld"))
    # - i xi^a sigma^mu_{a cdot} d_mu lambdabar^cdot D^dd
    for mu in range(4):
        for cd in range(2):
            for dd in range(2):
                c = SIG[mu][1][cd] * EPS_UP[cd][dd]
                if not c.iszero():
                    T.append(Term(-I_ * c, [(f"lb{SPIN[dd]}", [dv(mu)]), ("Dd",)], name="susy_dlbDd"))
    # - i sqrt2 xi^a psi_a phi^dd = - i sqrt2 psi_- phi^dd ;  - i sqrt2 xi_a F psi^{dd a} = + i sqrt2 F psi^{dd +}
    T.append(Term(-IR2, [("psi-",), ("phid",)], name="susy_psiphid"))
    T.append(Term(IR2, [("F",), ("psi+d",)], name="susy_Fpsid"))
    # + sqrt2 xi^b sigma^mu_{b adot} d_mu phibar psibar^{dd adot}
    for mu in range(4):
        for ad in range(2):
            c = SIG[mu][1][ad]
            if not c.iszero():
                T.append(Term(R2 * c, [("phib", [dv(mu)]), (f"psib{SPIN[ad]}d",)], name="susy_dphibpsibd"))
    # - sqrt2 xi^b sigma^mu_{b adot} d_mu psibar^adot Fbar^dd,  psibar^adot = eps^{adot bdot} psibar_bdot
    for mu in range(4):
        for ad in range(2):
            for bd in range(2):
                c = SIG[mu][1][ad] * EPS_UP[ad][bd]
                if not c.iszero():
                    T.append(Term(-R2 * c, [(f"psib{SPIN[bd]}", [dv(mu)]), ("Fbd",)], name="susy_dpsibFbd"))
    return T


# ----------------------------------------------------------------------------------------------------------------
# cubic interaction terms (eqs. L-vec, L-mat, L-pot, L-bv-xi at xi_0), coefficient g / W / Wbar stripped into
# the 'coupling' attribute via the colour tensor name: 'C' and 't' carry g, 'W', 'Wb' carry the superpotentials.
# colour = (tensor, slots): ('C', (i,j,k)) = C_{ABC} with A,B,C the colour of factors i,j,k;
#                           ('t', (iA, iJ, iI)) = (t_A)^J_I with A <- factor iA, upper J <- factor iJ, lower I <- iI;
#                           ('W', (i,j,k)) = W_{IJK};  ('Wb', (i,j,k)) = Wbar^{IJK}.
# ----------------------------------------------------------------------------------------------------------------
def cubic_terms():
    T = []
    C = lambda *s: ("C", tuple(s))
    t = lambda *s: ("t", tuple(s))
    # (L-vec) 1/2 g C_ABC (d_mu V_nu^A - d_nu V_mu^A) V_mu^B V_nu^C
    for mu in range(4):
        for nu in range(4):
            if mu == nu:
                continue
            T.append(Term(HALF, [(f"V{nu}", [dv(mu)]), (f"V{mu}",), (f"V{nu}",)], C(0, 1, 2), "VVV"))
            T.append(Term(-HALF, [(f"V{mu}", [dv(nu)]), (f"V{mu}",), (f"V{nu}",)], C(0, 1, 2), "VVV"))
    # (L-vec) -i g C_ABC lambdabar_adot^A sigmabar^{mu adot b} V_mu^B lambda_b^C
    for mu in range(4):
        for ad in range(2):
            for b in range(2):
                c = SIGBAR[mu][ad][b]
                if not c.iszero():
                    T.append(Term(-I_ * c, [(f"lb{SPIN[ad]}",), (f"V{mu}",), (f"lam{SPIN[b]}",)], C(0, 1, 2), "lbVlam"))
    # (L-mat) -i g (d_mu phibar_I) V_mu^A (t_A)^I_J phi^J + i g V_mu^A phibar_J (t_A)^J_I d_mu phi^I
    for mu in range(4):
        T.append(Term(-I_, [("phib", [dv(mu)]), (f"V{mu}",), ("phi",)], t(1, 0, 2), "phibVphi"))
        T.append(Term(I_, [(f"V{mu}",), ("phib",), ("phi", [dv(mu)])], t(0, 1, 2), "phibVphi"))
    # (L-mat) -g psibar_adot sigmabar^{mu adot b} V_mu psi_b
    for mu in range(4):
        for ad in range(2):
            for b in range(2):
                c = SIGBAR[mu][ad][b]
                if not c.iszero():
                    T.append(Term(-c, [(f"psib{SPIN[ad]}",), (f"V{mu}",), (f"psi{SPIN[b]}",)], t(1, 0, 2), "psibVpsi"))
    # (L-mat) + i sqrt2 g phibar_J (t_A)^J_I lambda^{aA} psi_a^I ,  lambda^a = eps^{ab} lambda_b
    for a in range(2):
        for b in range(2):
            e = EPS_UP[a][b]
            if not e.iszero():
                T.append(Term(IR2 * e, [("phib",), (f"lam{SPIN[b]}",), (f"psi{SPIN[a]}",)], t(1, 0, 2), "Yuk_phiblampsi"))
    # (L-mat) - i sqrt2 g psibar_{adot J} (t_A)^J_I lambdabar^{adot A} phi^I
    for ad in range(2):
        for bd in range(2):
            e = EPS_UP[ad][bd]
            if not e.iszero():
                T.append(Term(-IR2 * e, [(f"psib{SPIN[ad]}",), (f"lb{SPIN[bd]}",), ("phi",)], t(1, 0, 2), "Yuk_psiblbphi"))
    # (L-mat) + g D^A phibar_J (t_A)^J_I phi^I
    T.append(Term(ONE, [("D",), ("phib",), ("phi",)], t(0, 1, 2), "Dphibphi"))
    # (L-pot) - 1/2 W_IJK F^I phi^J phi^K ; + 1/2 W_IJK phi^K psi^{aI} psi_a^J
    T.append(Term(-HALF, [("F",), ("phi",), ("phi",)], ("W", (0, 1, 2)), "W_Fphiphi"))
    for a in range(2):
        for b in range(2):
            e = EPS_UP[a][b]
            if not e.iszero():
                T.append(Term(HALF * e, [("phi",), (f"psi{SPIN[b]}",), (f"psi{SPIN[a]}",)], ("W", (1, 2, 0)), "W_phipsipsi"))
    # (L-pot) - 1/2 Wbar^IJK Fbar_I phibar_J phibar_K ; + 1/2 Wbar^IJK phibar_K psibar_{adot I} psibar^adot_J
    T.append(Term(-HALF, [("Fb",), ("phib",), ("phib",)], ("Wb", (0, 1, 2)), "Wb_Fbphibphib"))
    for ad in range(2):
        for bd in range(2):
            e = EPS_UP[ad][bd]
            if not e.iszero():
                T.append(Term(HALF * e, [("phib",), (f"psib{SPIN[ad]}",), (f"psib{SPIN[bd]}",)], ("Wb", (1, 2, 0)),
                              "Wb_phibpsibpsib"))
    # ---------------- L-bv-xi ----------------
    # - g C^A_BC V_mu^B c^C V^{mu dd}_A
    for mu in range(4):
        T.append(Term(-ONE, [(f"V{mu}",), ("c",), (f"V{mu}d",)], C(2, 0, 1), "BV_VcVd"))
    # + (S_L^{mu nu})_a^+ g C^A_BC V_mu^B V_nu^C lambda^{dd a}_A
    for a in range(2):
        for mu in range(4):
            for nu in range(4):
                c = SL(mu, nu, a, 0)
                if not c.iszero():
                    T.append(Term(c, [(f"V{mu}",), (f"V{nu}",), (f"lam{SPIN[a]}d",)], C(2, 0, 1), "BV_VVlamd"))
    # + g C^A_BC c^B lambda_a^C lambda^{dd a}_A ; + g C^A_BC c^B lambdabar_adot^C lambdabar^{dd adot}_A
    for a in range(2):
        T.append(Term(ONE, [("c",), (f"lam{SPIN[a]}",), (f"lam{SPIN[a]}d",)], C(2, 0, 1), "BV_clamlamd"))
        T.append(Term(ONE, [("c",), (f"lb{SPIN[a]}",), (f"lb{SPIN[a]}d",)], C(2, 0, 1), "BV_clblbd"))
    # - i g sigma^mu_{- cdot} C^A_BC V_mu^B lambdabar^{cdot C} D^dd_A
    for mu in range(4):
        for cd in range(2):
            for dd in range(2):
                c = SIG[mu][1][cd] * EPS_UP[cd][dd]
                if not c.iszero():
                    T.append(Term(-I_ * c, [(f"V{mu}",), (f"lb{SPIN[dd]}",), ("Dd",)], C(2, 0, 1), "BV_VlbDd"))
    # + g C^A_BC c^B D^C D^dd_A ; + g/2 C^A_BC c^B c^C c^dd_A
    T.append(Term(ONE, [("c",), ("D",), ("Dd",)], C(2, 0, 1), "BV_cDDd"))
    T.append(Term(HALF, [("c",), ("c",), ("cd",)], C(2, 0, 1), "BV_cccd"))
    # matter BRST: - i g c^A (t_A)^I_J phi^J phi^dd_I ; - i g c (t)^I_J psi_a^J psi^{dd a}_I ; - i g c t F F^dd
    T.append(Term(-I_, [("c",), ("phi",), ("phid",)], t(0, 2, 1), "BV_cphiphid"))
    for a in range(2):
        T.append(Term(-I_, [("c",), (f"psi{SPIN[a]}",), (f"psi{SPIN[a]}d",)], t(0, 2, 1), "BV_cpsipsid"))
    T.append(Term(-I_, [("c",), ("F",), ("Fd",)], t(0, 2, 1), "BV_cFFd"))
    # + i g c^A phibar_J (t_A)^J_I phibar^{dd I}
    T.append(Term(I_, [("c",), ("phib",), ("phibd",)], t(0, 1, 2), "BV_cphibphibd"))
    # + sqrt2 xi^b sigma^mu_{b adot} (i g V_mu^A phibar_J (t_A)^J_I) psibar^{dd adot I}
    for mu in range(4):
        for ad in range(2):
            c = SIG[mu][1][ad]
            if not c.iszero():
                T.append(Term(IR2 * c, [(f"V{mu}",), ("phib",), (f"psib{SPIN[ad]}d",)], t(0, 1, 2), "BV_Vphibpsibd"))
    # + i g c^A psibar_{adot J} (t_A)^J_I psibar^{dd adot I}
    for ad in range(2):
        T.append(Term(I_, [("c",), (f"psib{SPIN[ad]}",), (f"psib{SPIN[ad]}d",)], t(0, 1, 2), "BV_cpsibpsibd"))
    # - sqrt2 xi^b sigma^mu_{b adot} (i g V_mu^A psibar^adot_J (t_A)^J_I) Fbar^{dd I}
    for mu in range(4):
        for ad in range(2):
            for bd in range(2):
                c = SIG[mu][1][ad] * EPS_UP[ad][bd]
                if not c.iszero():
                    T.append(Term(-IR2 * c, [(f"V{mu}",), (f"psib{SPIN[bd]}",), ("Fbd",)], t(0, 1, 2), "BV_VpsibFbd"))
    # + 2 g xi^a lambda_a^A phibar_J (t_A)^J_I Fbar^{dd I} = 2 g lambda_- phibar t Fbar^dd
    T.append(Term(Q2(2), [("lam-",), ("phib",), ("Fbd",)], t(0, 1, 2), "BV_lamphibFbd"))
    # + i g c^A Fbar_J (t_A)^J_I Fbar^{dd I}
    T.append(Term(I_, [("c",), ("Fb",), ("Fbd",)], t(0, 1, 2), "BV_cFbFbd"))
    return T


def coupling_of(term):
    """power-counting tag of a cubic term: 'g' (C, t tensors), 'W', 'Wb'"""
    return {"C": "g", "t": "g", "W": "W", "Wb": "Wb"}[term.colour[0]]


# ----------------------------------------------------------------------------------------------------------------
# s x = {S_2, x} derived from a list of quadratic terms
# ----------------------------------------------------------------------------------------------------------------
def derive_Q(terms):
    """returns op(letter, k) -> LC  (k: 4-vector of Polys, incoming momentum of the letter)"""
    def op(x, k):
        target = conj(x)               # remove conj(x) by right derivative
        sign_bracket = ONE if isfield(x) else -ONE     # {S, phi} = d_r S/d phi^dd ; {S, phi^dd} = - d_r S/d phi
        mk = [kk.scale(-1) for kk in k]
        out = {}
        for T in terms:
            for j, L in enumerate(T.letters):
                if L != target:
                    continue
                # right derivative sign: move factor j to the right end
                after = sum(par(T.letters[l]) for l in range(j + 1, len(T.letters)))
                sgn = -1 if (par(L) * after) % 2 else 1
                rest = [l for l in range(len(T.letters)) if l != j]
                assert len(rest) == 1
                r = rest[0]
                legmom = [None] * len(T.letters)
                legmom[j] = mk                 # integration by parts: derivative on the removed factor at -k
                legmom[r] = k
                P = T.momentum_factor(legmom).scale(sign_bracket * sgn)
                out = lc_add(out, {T.letters[r]: P})
        return out
    return op


# ----------------------------------------------------------------------------------------------------------------
# printed operators of Chapter 5 (on letters), kappa = delta
# ----------------------------------------------------------------------------------------------------------------
def Vbis(a, ad):
    """V_{a adot} = sigma^mu_{a adot} V_mu  as LC"""
    out = {}
    for mu in range(4):
        c = SIG[mu][a][ad]
        if not c.iszero():
            out = lc_add(out, lc_term(f"V{mu}", c))
    return out


def Vbis_up(a, ad):
    """V_a^{adot} = eps^{adot bdot} V_{a bdot}"""
    out = {}
    for bd in range(2):
        e = EPS_UP[ad][bd]
        if not e.iszero():
            out = lc_add(out, lc_scale(Vbis(a, bd), e))
    return out


def Vd_bis(a, ad):
    """V^{dd a adot} = -1/2 sigmabar_mu^{adot a} V^{mu dd}"""
    out = {}
    for mu in range(4):
        c = SIGBAR[mu][ad][a] * Q2(Fr(-1, 2))
        if not c.iszero():
            out = lc_add(out, lc_term(f"V{mu}d", c))
    return out


def up_dot(base, ad):
    """X^{adot} = eps^{adot bdot} X_{bdot} for lower-index letters base+/base-"""
    out = {}
    for bd in range(2):
        e = EPS_UP[ad][bd]
        if not e.iszero():
            out = lc_add(out, lc_term(f"{base}{SPIN[bd]}", e))
    return out


def dn_dot(base, ad):
    """X_{adot} = eps_{adot bdot} X^{bdot} for upper-index letters base+d/base-d (antifields)"""
    out = {}
    for bd in range(2):
        e = EPS_DN[ad][bd]
        if not e.iszero():
            out = lc_add(out, lc_term(f"{base}{SPIN[bd]}d", e))
    return out


def lc_mul_poly(A, P):
    return {k: v * P for k, v in A.items() if not (v * P).iszero()}


def apply_op(op, A, k):
    """extend op linearly to an LC A at momentum k"""
    out = {}
    for L, c in A.items():
        out = lc_add(out, lc_mul_poly(op(L, k), c))
    return out


def QGF_cov(sigma):
    """eq:QGF-t-explicit (kappa = delta); sigma a number (Fraction)"""
    sg = Q2(sigma)
    hs = Q2(Fr(1, 2) * (1 - Fr(sigma) ** 2))

    def op(x, k):
        out = {}
        if x.startswith("V") and x[1].isdigit() and len(x) == 2:          # V_mu
            mu = int(x[1])
            out = lc_add(out, lc_term(f"V{mu}d", -ONE))
            out = lc_add(out, {"Dd": dmu(k, mu).scale(I_ * sg)})
            out = lc_add(out, {"cp": dmu(k, mu).scale(hs)})
            out = lc_add(out, {"Bpd": dmu(k, mu).scale(-1)})
        elif x == "D":
            for mu in range(4):
                out = lc_add(out, {f"V{mu}d": dmu(k, mu).scale(-I_ * sg)})
            out = lc_add(out, {"Dd": ksq(k)})
        elif x == "Bp":
            for mu in range(4):
                out = lc_add(out, {f"V{mu}d": dmu(k, mu)})
            out = lc_add(out, {"cp": ksq(k)})
        elif x == "c":
            for mu in range(4):
                out = lc_add(out, {f"V{mu}": dmu(k, mu)})
            out = lc_add(out, lc_term("D", I_ * sg))
            out = lc_add(out, lc_term("Bp", hs))
            out = lc_add(out, lc_term("cpd", ONE))
        elif x == "cp":
            out = lc_term("cd", -ONE)
        elif x.startswith("V") and x.endswith("d") and len(x) == 3:       # V^{mu dd}
            mu = int(x[1])
            out = {"cd": dmu(k, mu).scale(-1)}
        elif x == "Dd":
            out = lc_term("cd", I_ * sg)
        elif x == "Bpd":
            out = lc_term("cd", hs)
        elif x == "cpd":
            for mu in range(4):
                out = lc_add(out, {f"V{mu}d": dmu(k, mu).scale(hs)})
            out = lc_add(out, {"Bpd": ksq(k).scale(-1)})
        elif x in ("lam+", "lam-"):
            a = SPIN.index(x[3])
            for bd in range(2):
                out = lc_add(out, {f"lb{SPIN[bd]}d": dbis(k, a, bd).scale(I_)})     # i sigma^mu d_mu = i d_{a bdot}
        elif x in ("lb+", "lb-"):
            ad = SPIN.index(x[2])
            for b in range(2):
                out = lc_add(out, {f"lam{SPIN[b]}d": dbis(k, b, ad).scale(I_)})
        elif x == "phi":
            out = lc_term("phibd", -ONE)
        elif x == "phib":
            out = lc_term("phid", -ONE)
        elif x == "F":
            out = {"Fbd": ksq(k)}
        elif x == "Fb":
            out = {"Fd": ksq(k)}
        elif x in ("psi+", "psi-"):
            a = SPIN.index(x[3])
            for bd in range(2):
                out = lc_add(out, {f"psib{SPIN[bd]}d": dbis(k, a, bd).scale(I_)})
        elif x in ("psib+", "psib-"):
            ad = SPIN.index(x[4])
            for b in range(2):
                out = lc_add(out, {f"psi{SPIN[b]}d": dbis(k, b, ad).scale(I_)})
        return out
    return op


def QBV_printed():
    """eq:QBV-full"""
    def op(x, k):
        out = {}
        if len(x) == 2 and x[0] == "V":
            mu = int(x[1])
            out = {"c": dmu(k, mu).scale(-1)}
        elif x == "cp":
            out = lc_term("Bp", ONE)
        elif x == "Bpd":
            out = lc_term("cpd", -ONE)
        elif len(x) == 3 and x[0] == "V" and x[2] == "d":
            mu = int(x[1])
            # (delta^{mu nu} nabla^2 - d^mu d^nu) V_nu,  nabla^2 -> -k^2
            for nu in range(4):
                c = Poly()
                if nu == mu:
                    c = c + ksq(k).scale(-1)
                c = c - dmu(k, mu) * dmu(k, nu)
                out = lc_add(out, {f"V{nu}": c})
        elif x == "cd":
            for mu in range(4):
                out = lc_add(out, {f"V{mu}d": dmu(k, mu)})
        elif x == "Dd":
            out = lc_term("D", ONE)
        elif x in ("lam+d", "lam-d"):
            a = SPIN.index(x[3])
            # - i sigmabar^{mu bdot a} d_mu lambdabar_bdot
            for bd in range(2):
                c = Poly()
                for mu in range(4):
                    s = SIGBAR[mu][bd][a]
                    if not s.iszero():
                        c = c + dmu(k, mu).scale(-I_ * s)
                out = lc_add(out, {f"lb{SPIN[bd]}": c})
        elif x in ("lb+d", "lb-d"):
            ad = SPIN.index(x[2])
            for b in range(2):
                c = Poly()
                for mu in range(4):
                    s = SIGBAR[mu][ad][b]
                    if not s.iszero():
                        c = c + dmu(k, mu).scale(-I_ * s)
                out = lc_add(out, {f"lam{SPIN[b]}": c})
        elif x == "phid":
            out = {"phib": ksq(k).scale(-1)}
        elif x == "phibd":
            out = {"phi": ksq(k).scale(-1)}
        elif x == "Fd":
            out = lc_term("Fb", ONE)
        elif x == "Fbd":
            out = lc_term("F", ONE)
        elif x in ("psi+d", "psi-d"):
            a = SPIN.index(x[3])
            for bd in range(2):
                c = Poly()
                for mu in range(4):
                    s = SIGBAR[mu][bd][a]
                    if not s.iszero():
                        c = c + dmu(k, mu).scale(-I_ * s)
                out = lc_add(out, {f"psib{SPIN[bd]}": c})
        elif x in ("psib+d", "psib-d"):
            ad = SPIN.index(x[4])
            for b in range(2):
                c = Poly()
                for mu in range(4):
                    s = SIGBAR[mu][ad][b]
                    if not s.iszero():
                        c = c + dmu(k, mu).scale(-I_ * s)
                out = lc_add(out, {f"psi{SPIN[b]}": c})
        return out
    return op


def dsusy_printed():
    """eq:dsusy-full (f^(1)_{+-}, f^(1)_{--} from Appendix A)"""
    def fpm(k):        # f_{+-} = 1/2 (d_{+a} V_-^a + d_{-a} V_+^a)
        out = {}
        for ad in range(2):
            out = lc_add(out, lc_mul_poly(Vbis_up(1, ad), dbis(k, 0, ad).scale(HALF)))
            out = lc_add(out, lc_mul_poly(Vbis_up(0, ad), dbis(k, 1, ad).scale(HALF)))
        return out

    def fmm(k):        # f_{--} = d_{-a} V_-^a
        out = {}
        for ad in range(2):
            out = lc_add(out, lc_mul_poly(Vbis_up(1, ad), dbis(k, 1, ad)))
        return out

    def Vbis_lc_op(x, k):
        return None

    def op(x, k):
        out = {}
        if len(x) == 2 and x[0] == "V":
            # dsusy V_{+adot} = -2 lambdabar_adot, dsusy V_{-adot} = 0  ->  V_mu = -1/2 sigmabar_mu^{adot a} V_{a adot}
            mu = int(x[1])
            for ad in range(2):
                c = SIGBAR[mu][ad][0] * Q2(Fr(-1, 2))
                if not c.iszero():
                    out = lc_add(out, lc_term(f"lb{SPIN[ad]}", c * Q2(-2)))
        elif x == "lam+":
            out = lc_add(lc_term("D", -ONE), lc_scale(fpm(k), I_))
        elif x == "lam-":
            out = lc_scale(fmm(k), I_)
        elif x == "D":
            for cd in range(2):
                # - i d_{- cdot} lambdabar^cdot
                out = lc_add(out, lc_mul_poly(up_dot("lb", cd), dbis(k, 1, cd).scale(-I_)))
        elif len(x) == 3 and x[0] == "V" and x[2] == "d":
            # V^{mu dd} = sum sigma^mu_{a adot} V^{dd a adot}; dsusy V^{dd + adot} = -i/2 d_-^adot lambda^{dd +},
            # dsusy V^{dd - adot} = -i/2 d_+^adot lambda^{dd +} - i d_-^adot lambda^{dd -}
            mu = int(x[1])
            for ad in range(2):
                sp_ = SIG[mu][0][ad]
                sm_ = SIG[mu][1][ad]
                if not sp_.iszero():
                    out = lc_add(out, {"lam+d": dbis_up(k, 1, ad).scale(Q2(0, Fr(-1, 2)) * sp_)})
                if not sm_.iszero():
                    out = lc_add(out, {"lam+d": dbis_up(k, 0, ad).scale(Q2(0, Fr(-1, 2)) * sm_)})
                    out = lc_add(out, {"lam-d": dbis_up(k, 1, ad).scale(-I_ * sm_)})
        elif x in ("lb+d", "lb-d"):
            ad = SPIN.index(x[2])
            # -2 V^{dd + adot} - i d_-^adot D^dd
            out = lc_add(out, lc_scale(Vd_bis(0, ad), Q2(-2)))
            out = lc_add(out, {"Dd": dbis_up(k, 1, ad).scale(-I_)})
        elif x == "Dd":
            out = lc_term("lam+d", ONE)
        elif x == "phi":
            out = lc_term("psi-", -IR2)
        elif x == "psi+":
            out = lc_term("F", IR2)
        elif x in ("psib+", "psib-"):
            ad = SPIN.index(x[4])
            out = {"phib": dbis(k, 1, ad).scale(R2)}
        elif x == "Fb":
            for ad in range(2):
                out = lc_add(out, lc_mul_poly(up_dot("psib", ad), dbis(k, 1, ad).scale(-R2)))
        elif x == "psi-d":
            out = lc_term("phid", -IR2)
        elif x == "Fd":
            out = lc_term("psi+d", -IR2)
        elif x == "phibd":
            for ad in range(2):
                # sqrt2 d_{- adot} psibar^{dd adot}
                out = lc_add(out, {f"psib{SPIN[ad]}d": dbis(k, 1, ad).scale(R2)})
        elif x in ("psib+d", "psib-d"):
            ad = SPIN.index(x[4])
            out = {"Fbd": dbis_up(k, 1, ad).scale(-R2)}
        return out
    return op


def op_sum(*ops, coeffs=None):
    coeffs = coeffs or [1] * len(ops)

    def op(x, k):
        out = {}
        for o, c in zip(ops, coeffs):
            r = o(x, k)
            out = lc_add(out, r if (isinstance(c, int) and c == 1) else lc_scale(r, c))
        return out
    return op


def op_compose(A, B):
    """(A o B) x = A(B x)"""
    def op(x, k):
        return apply_op(A, B(x, k), k)
    return op


def op_commutator(A, B, pA, pB):
    """graded commutator [A,B] = AB - (-1)^{pA pB} BA"""
    s = -1 if (pA * pB) % 2 else 1

    def op(x, k):
        return lc_add(apply_op(A, B(x, k), k), apply_op(B, A(x, k), k), -s)
    return op


# ----------------------------------------------------------------------------------------------------------------
# holomorphic letters, iota, pi, P_ac0 (Theorem split, tab:components)
# ----------------------------------------------------------------------------------------------------------------
HOL = ["h_c0", "h_c1+", "h_c1-", "h_c2", "h_b0", "h_b1+", "h_b1-", "h_b2",
       "h_g0", "h_g1+", "h_g1-", "h_g2", "h_be0", "h_be1+", "h_be1-", "h_be2"]


def pi_op():
    """eq:pi-explicit: sE letter -> LC over hol letters (form components: upper dotted index for (0,1))"""
    def op(x, k):
        out = {}
        if x == "phib":
            out = lc_term("h_g0", ONE)
        elif x in ("psib+", "psib-"):
            # psibar_{adot} = eps_{adot bdot} psibar^{bdot};  pi(psibar^{bdot}) = -2 sqrt2 gamma1^{bdot}
            ad = SPIN.index(x[4])
            for bd in range(2):
                e = EPS_DN[ad][bd]
                if not e.iszero():
                    out = lc_add(out, lc_term(f"h_g1{SPIN[bd]}", e * Q2(0, 0, -2)))
        elif x == "phid":
            for ad in range(2):
                out = lc_add(out, {f"h_g1{SPIN[ad]}": dbis(k, 0, ad).scale(2)})
        elif x == "Fb":
            out = lc_term("h_g2", Q2(8))
        elif x == "psi+d":
            out = lc_term("h_g2", Q2(0, 0, 0, -4))
        elif x == "Fbd":
            out = lc_term("h_be0", Q2(Fr(-2, 3)))
        elif x == "psi+":
            out = lc_term("h_be0", Q2(0, 0, 0, Fr(1, 3)))
        elif x in ("psib+d", "psib-d"):
            ad = SPIN.index(x[4])
            out = lc_term(f"h_be1{SPIN[ad]}", Q2(0, 0, -2))
        elif x == "phibd":
            out = lc_term("h_be2", Q2(-8))
        elif x == "c":
            out = lc_term("h_c0", ONE)
        elif x in ("lb+", "lb-"):
            ad = SPIN.index(x[2])
            out = {"h_c0": dbis(k, 0, ad).scale(Q2(Fr(-1, 2)))}
        elif len(x) == 2 and x[0] == "V":
            # V_mu = -1/2 sigmabar_mu^{bdot b} V_{b bdot}; pi(V_{+bdot}) = 0, V_{-bdot} = eps_{bdot cdot} V_-^cdot,
            # pi(V_-^cdot) = 2 c1^cdot
            mu = int(x[1])
            for bd in range(2):
                s = SIGBAR[mu][bd][1] * Q2(Fr(-1, 2))
                if s.iszero():
                    continue
                for cd in range(2):
                    e = EPS_DN[bd][cd]
                    if not e.iszero():
                        out = lc_add(out, lc_term(f"h_c1{SPIN[cd]}", s * e * Q2(2)))
        elif x == "D":
            for ad in range(2):
                out = lc_add(out, {f"h_c1{SPIN[ad]}": dbis(k, 0, ad).scale(I_)})
        elif x == "lam+d":
            for ad in range(2):
                out = lc_add(out, {f"h_c1{SPIN[ad]}": dbis(k, 0, ad).scale(-I_)})
        elif x == "lam-":
            out = lc_term("h_c2", Q2(0, 4))
        elif len(x) == 3 and x[0] == "V" and x[2] == "d":
            # V^{nu dd} = sum_{a adot} sigma^nu_{a adot} V^{dd a adot}; pi(V^{dd + adot}) = -2 d_+^adot c2,
            # pi(V^{dd - adot}) = 4 b1^adot
            nu = int(x[1])
            for ad in range(2):
                sp_ = SIG[nu][0][ad]
                sm_ = SIG[nu][1][ad]
                if not sp_.iszero():
                    out = lc_add(out, {"h_c2": dbis_up(k, 0, ad).scale(Q2(-2) * sp_)})
                if not sm_.iszero():
                    out = lc_add(out, lc_term(f"h_b1{SPIN[ad]}", Q2(4) * sm_))
        elif x == "lam-d":
            out = lc_term("h_b0", Q2(0, 2))
        elif x == "cd":
            out = lc_term("h_b2", Q2(-8))
        return out
    return op


def iota_op():
    """tab:components: hol letter -> LC over sE letters"""
    def op(x, k):
        out = {}
        if x == "h_c0":
            out = lc_term("c", ONE)
        elif x in ("h_c1+", "h_c1-"):
            ad = SPIN.index(x[4])
            out = lc_scale(Vbis_up(1, ad), HALF)
        elif x == "h_c2":
            out = lc_term("lam-", Q2(0, Fr(-1, 4)))
        elif x == "h_b0":
            # -1/4 f^(1)_{++} - i/2 lambda^{dd -};  f_{++} = d_{+adot} V_+^adot
            for ad in range(2):
                out = lc_add(out, lc_mul_poly(Vbis_up(0, ad), dbis(k, 0, ad).scale(Q2(Fr(-1, 4)))))
            out = lc_add(out, lc_term("lam-d", Q2(0, Fr(-1, 2))))
        elif x in ("h_b1+", "h_b1-"):
            ad = SPIN.index(x[4])
            out = lc_scale(Vd_bis(1, ad), Q2(Fr(1, 4)))
            g = dbis_up(k, 0, ad).scale(Q2(0, Fr(1, 8)))
            out = lc_add(out, {"lam+": g})
            out = lc_add(out, {"Dd": g})
        elif x == "h_b2":
            out = lc_term("cd", Q2(Fr(-1, 8)))
            for ad in range(2):
                out = lc_add(out, {f"lb{SPIN[ad]}d": dbis(k, 0, ad).scale(Q2(Fr(-1, 16)))})
        elif x == "h_g0":
            out = lc_term("phib", ONE)
        elif x in ("h_g1+", "h_g1-"):
            ad = SPIN.index(x[4])
            out = lc_scale(up_dot("psib", ad), Q2(0, 0, Fr(-1, 4)))     # -1/(2 sqrt2) = -sqrt2/4
        elif x == "h_g2":
            out = lc_add(lc_term("Fb", Q2(Fr(1, 12))), lc_term("psi+d", Q2(0, 0, 0, Fr(1, 24))))
        elif x == "h_be0":
            out = lc_add(lc_term("Fbd", -ONE), lc_term("psi+", Q2(0, 0, 0, Fr(-1, 2))))
        elif x in ("h_be1+", "h_be1-"):
            ad = SPIN.index(x[5])
            out = lc_term(f"psib{SPIN[ad]}d", Q2(0, 0, Fr(-1, 4)))
            out = lc_add(out, {"phi": dbis_up(k, 0, ad).scale(Q2(Fr(-1, 4)))})
        elif x == "h_be2":
            out = lc_term("phibd", Q2(Fr(-1, 8)))
        return out
    return op


def Pac0_op():
    """eq:h0-chiral, eq:h0-vector"""
    def op(x, k):
        out = {}
        if x == "psi-":
            out = lc_term("phi", Q2(0, 0, 0, Fr(1, 2)))           # i/sqrt2
        elif x == "phid":
            out = lc_term("psi-d", Q2(0, 0, 0, Fr(1, 2)))
        elif x == "F":
            out = lc_add(lc_term("Fbd", Q2(Fr(1, 3))), lc_term("psi+", Q2(0, 0, 0, Fr(-1, 3))))
        elif x == "Fb":
            out = lc_term("Fd", Q2(Fr(1, 3)))
        elif x == "psi+d":
            out = lc_term("Fd", Q2(0, 0, 0, Fr(1, 3)))
        elif x in ("lb+", "lb-"):
            ad = SPIN.index(x[2])
            out = lc_scale(Vbis(0, ad), Q2(Fr(-1, 2)))
        elif len(x) == 3 and x[0] == "V" and x[2] == "d":
            # P V^{dd + adot} = -1/2 lambdabar^{dd adot}; P V^{dd - adot} = 0. Decompose V^{mu dd} = sum sigma V^{dd a adot}
            mu = int(x[1])
            for ad in range(2):
                sp_ = SIG[mu][0][ad]
                if not sp_.iszero():
                    out = lc_add(out, lc_term(f"lb{SPIN[ad]}d", sp_ * Q2(Fr(-1, 2))))
        elif x == "D":
            out = lc_term("lam+", -ONE)
        elif x == "Bp":
            out = lc_term("cp", ONE)
        elif x == "lam+d":
            out = lc_add(lc_term("lam+", ONE), lc_term("Dd", ONE))
        elif x == "cpd":
            out = lc_term("Bpd", -ONE)
        return out
    return op


def iota_pi():
    return op_compose(iota_op(), pi_op())


def gauge_family_ops(sigma=1):
    """returns dict with Q_std, Q_hol, Q_in, Q_out, Q_ac, Q_mid, Q_split (ops on sE letters)"""
    Qs = QGF_cov(sigma)
    IP = iota_pi()

    def ident(x, k):
        return lc_term(x, ONE)

    one_m_IP = op_sum(ident, IP, coeffs=[1, -1])
    Qhol = op_compose(IP, op_compose(Qs, IP))
    Qin = op_compose(IP, op_compose(Qs, one_m_IP))
    Qout = op_compose(one_m_IP, op_compose(Qs, IP))
    Qac = op_compose(one_m_IP, op_compose(Qs, one_m_IP))
    Qmid = op_sum(Qhol, Qac)
    P0 = Pac0_op()

    def kP0(x, k):
        return lc_mul_poly(P0(x, k), ksq(k))

    Qsplit = op_sum(Qhol, kP0)
    return dict(Qstd=Qs, Qhol=Qhol, Qin=Qin, Qout=Qout, Qac=Qac, Qmid=Qmid, Qsplit=Qsplit, IP=IP, P0=P0)


def family_op(which, ops):
    """QGF_{t,0} = (1-t) Q_std + t Q_mid  (which='t');  QGF_{1,t'} = (1-t') Q_mid + t' Q_split (which='tp');
    the parameter is the polynomial variable s (index 12)."""
    s = Poly.var(SVAR)
    one_m_s = Poly.const(1) - s
    A, B = (ops["Qstd"], ops["Qmid"]) if which == "t" else (ops["Qmid"], ops["Qsplit"])

    def op(x, k):
        return lc_add(lc_mul_poly(A(x, k), one_m_s), lc_mul_poly(B(x, k), s))
    return op


def fixed_op(op_, cache=True):
    """memoize an operator on (letter, momentum-key)"""
    store = {}

    def op(x, k, key=None):
        if key is None:
            return op_(x, k)
        kk = (x, key)
        if kk not in store:
            store[kk] = op_(x, k)
        return store[kk]
    return op


# ----------------------------------------------------------------------------------------------------------------
# propagator of a gauge-fixing operator
# ----------------------------------------------------------------------------------------------------------------
def prop_numerator(QGF, u, v, k):
    """N(u,v)(k) with <u(-k) v(k)> = N(u,v)(k) D(k):
       N = s(u) w(v) [QGF u(-k)]_{conj v},  s = -1 even / +1 odd,  w = +1 field / -1 antifield"""
    mk = [kk.scale(-1) for kk in k]
    img = QGF(u, mk)
    c = img.get(conj(v))
    if c is None:
        return Poly()
    s = ONE if par(u) == 1 else -ONE
    w = ONE if isfield(v) else -ONE
    return c.scale(s * w)


# ----------------------------------------------------------------------------------------------------------------
# BPS letters as LCs of component letters (momentum k of the letter), kappa = delta
# ----------------------------------------------------------------------------------------------------------------
def bps_letter(name, k):
    if name == "c":
        return lc_term("c", ONE), "adj"
    if name == "phib":
        return lc_term("phib", ONE), "Rb"
    if name == "psihat":
        return lc_add(lc_term("psi+", ONE), lc_term("Fbd", -IR2)), "R"
    if name == "fhat":
        # fhat = f^(1)_{++} + 2 i lambda^{dd -},  f_{++} = d_{+adot} V_+^adot (nonlinear part: bubbles, see graphs)
        out = {}
        for ad in range(2):
            out = lc_add(out, lc_mul_poly(Vbis_up(0, ad), dbis(k, 0, ad)))
        out = lc_add(out, lc_term("lam-d", Q2(0, 2)))
        return out, "adj"
    if name == "lbar+":      # lambdabar_{+dot}
        return lc_term("lb+", ONE), "adj"
    if name == "lbar-":
        return lc_term("lb-", ONE), "adj"
    raise KeyError(name)


BPS = ["c", "phib", "psihat", "fhat"]
BPS_PARITY = {"c": 1, "phib": 0, "psihat": 1, "fhat": 0, "lbar+": 1, "lbar-": 1}
