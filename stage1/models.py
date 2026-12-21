"""Free off-shell N=1 models with one commuting chiral supersymmetry ghost xi.

Inputs are the two Stage 1 actions. With audit_cme, solve the classical
master equation for the coefficients separately and compare.  Conventions: Euclidean, two-component spinors,
sigma^mu=(sigma_i, i), sigmabar^mu=(-sigma_i, i), undotted xi.
"""
import sympy as sp
from bvlin import (Alg, Fld, ZERO, new_field, lag, lag_eps, mat_on, num_dot,
                   SIG, SIGB, sig2, Q, I)

xi1, xi2 = XI = sp.symbols("xi1 xi2")


def _solve_cme(alg, S, unknowns):
    SS = alg.bracket(S, S)
    eqs = set()
    for c in SS.values():
        poly = sp.Poly(sp.expand(c), *Q, xi1, xi2)
        for coeff in poly.coeffs():
            eqs.add(sp.factor(coeff))
    eqs = [e for e in eqs if e != 0]
    sols = sp.solve(eqs, unknowns, dict=True)
    return eqs, sols


def _sub_form(form, rep):
    return {k: sp.expand(sp.sympify(c).subs(rep)) for k, c in form.items()
            if sp.expand(sp.sympify(c).subs(rep)) != 0}


class Model:
    pass


def chiral(xi=XI, audit_cme=False):
    """Free Wess-Zumino multiplet: phi, psi, F and phib, psib, Fb."""
    alg = Alg()
    m = Model()
    m.alg = alg
    reg = {}          # name -> (Fld, antifield Fld, ids, twisted degree)

    def add(name, par, tdeg):
        f, fs, ids = new_field(alg, name, par)
        reg[name] = (f, fs, ids, tdeg)
        return f, fs

    # twisted degree of the *coordinate function*: gh - R, with R(xi)=1, R(phi)=0
    phi, phis = add("phi", 0, 0)
    psi, psis = zip(*[add(f"psi{a+1}", 1, 1) for a in range(2)])
    F, Fs = add("F", 0, 2)
    phib, phibs = add("phib", 0, 0)
    psib, psibs = zip(*[add(f"psib{a+1}", 1, -1) for a in range(2)])
    Fb, Fbs = add("Fb", 0, -2)
    psi, psis, psib, psibs = list(psi), list(psis), list(psib), list(psibs)

    k2, c, d = sp.symbols("k2 c d")
    S0 = {}
    for mu in range(4):
        S0 = alg.qadd(S0, lag(alg, phib.d(mu), phi.d(mu)))
        S0 = alg.qadd(S0, alg.qscale(I, lag_eps(alg, psib, mat_on(SIGB[mu], [p.d(mu) for p in psi]))))
    S0 = alg.qadd(S0, alg.qscale(k2, lag(alg, Fb, F)))

    xiv = sp.Matrix(xi)
    R = {}
    R["phi"] = num_dot(xi, psi)                                    # a = 1
    for a in range(2):
        R[f"psi{a+1}"] = xi[a] * F                                 # b = 1
    R["F"] = ZERO
    R["phib"] = ZERO
    for a in range(2):
        acc = ZERO
        for mu in range(4):
            acc = acc + (c * (SIGB[mu] * xiv)[a]) * phib.d(mu)
        R[f"psib{a+1}"] = acc
    acc = ZERO
    for mu in range(4):
        acc = acc + d * num_dot(list(SIGB[mu] * xiv), [p.d(mu) for p in psib])
    R["Fb"] = acc

    S = dict(S0)
    for name, (f, fs, ids, td) in reg.items():
        S = alg.qadd(S, lag(alg, fs, R[name]))

    sol = {c: I, d: -I / k2}
    if audit_cme:
        _, sols = _solve_cme(alg, S, [k2, c, d])
        assert sols == [sol], sols
    m.coeffs = {str(k): v for k, v in sol.items()}
    m.S = _sub_form(S, sol)
    m.reg = reg
    m.order = list(reg.keys())
    m.cme_residual = alg.bracket(m.S, m.S)
    return m


def vector(xi=XI, kappa=None, bg=None, gauge="susy", audit_cme=False):
    """Free abelian vector multiplet V_mu, lam, lamb, D with ghost c, antighost
    cp, multiplier B.  Gauge fermion  Psi = cp ( d.V + kappa D - bg/2 B ).
    gauge="lorenz" forces kappa=0."""
    alg = Alg()
    m = Model()
    m.alg = alg
    reg = {}

    def add(name, par, tdeg):
        f, fs, ids = new_field(alg, name, par)
        reg[name] = (f, fs, ids, tdeg)
        return f, fs

    V, Vs = zip(*[add(f"V{mu+1}", 0, 0) for mu in range(4)])
    lam, lams = zip(*[add(f"lam{a+1}", 1, -1) for a in range(2)])       # R=+1
    lamb, lambs = zip(*[add(f"lamb{a+1}", 1, 1) for a in range(2)])     # R=-1
    Dx, Dxs = add("D", 0, 0)
    gh, ghs = add("c", 1, 1)
    cp, cps = add("cp", 1, -1)
    Bx, Bxs = add("B", 0, 0)
    V, lam, lamb = list(V), list(lam), list(lamb)

    k2, b, z = sp.symbols("k2 b z")
    Fmn = [[V[nu].d(mu) - V[mu].d(nu) for nu in range(4)] for mu in range(4)]
    S0 = {}
    for mu in range(4):
        for nu in range(4):
            S0 = alg.qadd(S0, alg.qscale(sp.Rational(1, 4), lag(alg, Fmn[mu][nu], Fmn[mu][nu])))
        S0 = alg.qadd(S0, alg.qscale(I, lag_eps(alg, lamb, mat_on(SIGB[mu], [p.d(mu) for p in lam]))))
    S0 = alg.qadd(S0, alg.qscale(k2, lag(alg, Dx, Dx)))

    xiv = sp.Matrix(xi)
    R = {}
    for mu in range(4):
        R[f"V{mu+1}"] = gh.d(mu) + num_dot(xi, mat_on(SIG[mu], lamb))   # a = 1
    for a in range(2):
        acc = xi[a] * Dx                                                # y = 1
        for mu in range(4):
            for nu in range(4):
                coef = (sig2(mu, nu) * xiv)[a]
                if coef != 0:
                    acc = acc + (b * coef) * Fmn[mu][nu]
        R[f"lam{a+1}"] = acc
    for a in range(2):
        R[f"lamb{a+1}"] = ZERO
    acc = ZERO
    for mu in range(4):
        acc = acc + z * num_dot(xi, mat_on(SIG[mu], [p.d(mu) for p in lamb]))
    R["D"] = acc
    R["c"] = ZERO
    R["cp"] = Bx
    R["B"] = ZERO

    S = dict(S0)
    for name, (f, fs, ids, td) in reg.items():
        S = alg.qadd(S, lag(alg, fs, R[name]))

    sol = {b: -I, k2: -sp.S.Half, z: I}
    if audit_cme:
        _, sols = _solve_cme(alg, S, [k2, b, z])
        assert sols == [sol], sols
    m.coeffs = {str(k): v for k, v in sol.items()}
    Smin = _sub_form(S, sol)
    m.S_min = Smin
    m.cme_residual_min = alg.bracket(Smin, Smin)

    # ---- gauge fixing: canonical transformation Phi^+ -> Phi^+ + dPsi/dPhi ----
    kap = sp.Symbol("kappa") if kappa is None else kappa
    bgs = sp.Symbol("bg") if bg is None else bg
    if gauge == "lorenz":
        kap = 0
    gf = ZERO
    for mu in range(4):
        gf = gf + V[mu].d(mu)
    gf = gf + kap * Dx - (bgs / 2) * Bx
    Psi = lag(alg, cp, gf)
    sub = {}
    for name, (f, fs, (x, y, xs, ys), td) in reg.items():
        sub[xs] = Alg.ladd({xs: 1}, alg.dl(Psi, y))
        sub[ys] = Alg.ladd({ys: 1}, alg.dl(Psi, x))
    m.S = alg.substitute(Smin, sub)
    m.Psi = Psi
    m.kappa, m.bg = kap, bgs
    m.reg = reg
    m.order = list(reg.keys())
    m.cme_residual = alg.bracket(m.S, m.S)
    return m


def matrices(m):
    """Matrix of D=(S,.) on the +q coordinate functions, ordered fields then
    antifields; also the -q matrix, parities and twisted degrees."""
    alg = m.alg
    xs_ids = [m.reg[n][2][0] for n in m.order] + [m.reg[n][2][2] for n in m.order]
    ys_ids = [m.reg[n][2][1] for n in m.order] + [m.reg[n][2][3] for n in m.order]
    n = len(xs_ids)

    def mat(ids):
        pos = {g: k for k, g in enumerate(ids)}
        Mx = sp.zeros(n, n)
        for col, g in enumerate(ids):
            for k, cf in alg.D(m.S, g).items():
                assert k in pos, "momentum not conserved?"
                Mx[pos[k], col] = cf
        return Mx

    Mp, Mm = mat(xs_ids), mat(ys_ids)
    par = [alg.par[g] for g in xs_ids]
    tdeg = [m.reg[nm][3] for nm in m.order] + [-1 - m.reg[nm][3] for nm in m.order]
    names = [alg.names[g] for g in xs_ids]
    nf = len(m.order)
    Om = sp.zeros(n, n)          # Omega[I,J] = (z^I_+, z^J_-)
    for k in range(nf):
        Om[k, nf + k] = 1
        Om[nf + k, k] = -1
    return Mp, Mm, par, tdeg, names, Om
