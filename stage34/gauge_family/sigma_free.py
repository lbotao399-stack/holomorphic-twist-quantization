#!/usr/bin/env python3
"""Stage 34 / gauge_family: the covariant gauge family Q^GF_cov(sigma) of the article (ch05 eq. Psi-t-def,
prop:gauge) in the coordinates of the existing engines.

The engines (stage22 free model, stage23 vertices, stage31 one-loop engine) work in the coordinates shifted by the
standard-gauge fermion Psi_1 = -c'_A(d.V^A + i D^A).  The article's family is
    Psi_sigma = -c'_A (d.V^A + i sigma D^A + (1/2)(1 - sigma^2) kappa^{AB} B'_B),
with Q^GF_cov(0) = Q_LF and Q^GF_cov(1) = Q_std.  In unshifted coordinates Q_BV, d_susy and S_int do not depend on
sigma (article ch05); the whole sigma dependence sits in the gauge-fixing operator.  The same holds in the fixed
Psi_1-shifted coordinates: the shift by Psi_1 is a sigma-independent canonical transformation.  Here:

  * model(kind, sigma): the stage22 free model with Psi_sigma (vector block; the chiral block has no gauge fixing);
  * the antifield shift T_sigma from Psi_sigma-coordinates to Psi_1-coordinates (z^(1)_j = sum_k T[k,j] z^(sigma)_k),
    so that every derivation matrix transforms as X^(1) = T^-1 X^(sigma) T;
  * G_sigma := T^-1 (q^2 K_0(sigma)^-1) T, the gauge-fixing operator of Q^GF_cov(sigma) in Psi_1-coordinates,
    with K_0(sigma) the untwisted (xi = 0) kinetic block in Psi_sigma-coordinates;
  * Delta := M_tw - M_0 (xi = (0,1) minus xi = 0) in Psi_1-coordinates: the matrix of d_susy, which for sigma < 1 is
    a two-point vertex of the interaction (article ch05: "The quadratic functional S_susy^BV stays in the
    interaction"), because [Q_BV, Q^GF_cov(sigma)] = H but [d_susy, Q^GF_cov(sigma)] = (sigma - 1) X != 0.

Checks (exact, symbolic sigma and q): T^-1 M(sigma) T = M(1) for xi = (0,1) and xi = 0; [M_0, G_sigma] = q^2;
G_sigma^2 = 0; BV self-adjointness; G_1 = stage24 G0; [Delta, G_sigma] = (sigma - 1) X with X sigma-independent;
the chain G Delta G Delta G = 0 (at most one d_susy insertion per line); the article's propagator table
tab:sigma-propagators (VV = delta for all sigma, V-D mixing ~ sigma).
"""
from pathlib import Path
import importlib.util
import json
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("hbm_stage22", ROOT / "stage22/homotopy-bridge-manuscript.py")
H22 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(H22)
sys.path.insert(0, str(ROOT / "stage1"))
from bvlin import Alg, ZERO, new_field, lag, Q, I                      # noqa: E402
from models import Model, matrices, xi1, xi2                            # noqa: E402
from linalg import block_inverse                                        # noqa: E402

SIG, SIGB, EPS_UP, EPS_DOWN = H22.SIG, H22.SIGB, H22.EPS_UP, H22.EPS_DOWN
XI = sp.Matrix([xi1, xi2])
XI_LOWER = EPS_DOWN * XI
SIGMA = sp.Symbol("unused")          # the engine ring's spare variable slot 15 carries sigma
Q2 = sum(q * q for q in Q)


def zero(m):
    return all(sp.expand(x) == 0 for x in m)


def ex(m):
    return m.applyfunc(sp.expand)


def model(kind, sigma):
    """stage22 model() with the gauge fermion Psi_sigma; returns (model, Psi-replacement dict)"""
    if kind == "chiral":
        m = H22.model("chiral")
        return m, {}
    m = Model()
    m.alg = alg = Alg()
    m.reg = {}

    def add(name, parity, tdeg):
        field, antifield, ids = new_field(alg, name, parity)
        m.reg[name] = field, antifield, ids, tdeg
        return field, antifield

    S, R = {}, {}
    V, Vs = zip(*[add(f"V{mu}", 0, 0) for mu in range(4)])
    lam, lams = zip(*[add(name, 1, -1) for name in ("lambda_+", "lambda_-")])
    lamb, lambs = zip(*[add(name, 1, 1) for name in ("bar_lambda_dot+", "bar_lambda_dot-")])
    D, Ds = add("D", 0, 0)
    c, cs = add("c", 1, 1)
    cp, cps = add("cprime", 1, -1)
    B, Bs = add("Bprime", 0, 0)
    Fmn = [[V[nu].d(mu) - V[mu].d(nu) for nu in range(4)] for mu in range(4)]
    for mu in range(4):
        for nu in range(4):
            S = alg.qadd(S, alg.qscale(-sp.Rational(1, 4), lag(alg, Fmn[mu][nu], Fmn[mu][nu])))
        for da in range(2):
            for b in range(2):
                S = alg.qadd(S, alg.qscale(I * SIGB[mu][da, b], lag(alg, lamb[da], lam[b].d(mu))))
    S = alg.qadd(S, alg.qscale(sp.Rational(1, 2), lag(alg, D, D)))
    for mu in range(4):
        value = c.d(mu)
        for a in range(2):
            for da in range(2):
                for dc in range(2):
                    value = value + (-XI[a] * SIG[mu][a, da] * EPS_UP[da, dc]) * lamb[dc]
        R[f"V{mu}"] = value
    for a, name in enumerate(("lambda_+", "lambda_-")):
        value = XI_LOWER[a] * D
        for mu in range(4):
            for nu in range(4):
                sig2 = (SIG[mu] * SIGB[nu] - SIG[nu] * SIGB[mu]) / 4
                for b in range(2):
                    value = value + (-I * sig2[a, b] * XI_LOWER[b]) * Fmn[mu][nu]
        R[name] = value
    R["bar_lambda_dot+"] = R["bar_lambda_dot-"] = ZERO
    value = ZERO
    for mu in range(4):
        for a in range(2):
            for da in range(2):
                for dc in range(2):
                    value = value + (-I * XI[a] * SIG[mu][a, da] * EPS_UP[da, dc]) * lamb[dc].d(mu)
    R["D"] = value
    R["c"] = R["Bprime"] = ZERO
    R["cprime"] = B
    for name, (field, antifield, ids, tdeg) in m.reg.items():
        S = alg.qadd(S, lag(alg, R[name], antifield))
    # Psi_sigma = c'(d.V + i sigma D + (1/2)(1 - sigma^2) B'); at sigma = 1 this is stage22's Psi = c'(d.V + i D)
    gauge = (I * sigma) * D + (sp.Rational(1, 2) * (1 - sigma ** 2)) * B
    for mu in range(4):
        gauge = gauge + V[mu].d(mu)
    Psi = lag(alg, cp, gauge)
    replacement = {}
    for name, (field, antifield, (x, y, xs, ys), tdeg) in m.reg.items():
        replacement[xs] = Alg.ladd({xs: 1}, alg.dl(Psi, y))
        replacement[ys] = Alg.ladd({ys: 1}, alg.dl(Psi, x))
    S = alg.substitute(S, replacement)
    m.S = alg.qscale(-1, S)
    m.order = list(m.reg)
    return m, replacement


def shift_matrix(m, rep_from, rep_to):
    """T with z^(to)_j = sum_k T[k,j] z^(from)_k on the +q coordinate functions (fields, then antifields).
    phi^dd_unsh = phi^dd_(from) + R_from = phi^dd_(to) + R_to  =>  phi^dd_(to) = phi^dd_(from) + R_from - R_to."""
    alg = m.alg
    xs_ids = [m.reg[n][2][0] for n in m.order] + [m.reg[n][2][2] for n in m.order]
    pos = {g: k for k, g in enumerate(xs_ids)}
    n = len(xs_ids)
    T = sp.eye(n)
    for name in m.order:
        xs = m.reg[name][2][2]
        diff = Alg.ladd({k: v for k, v in rep_from.get(xs, {}).items() if k != xs},
                        {k: -v for k, v in rep_to.get(xs, {}).items() if k != xs})
        for k, v in diff.items():
            T[pos[k], pos[xs]] += v
    return ex(T)


def data(kind, check=True):
    """sigma-dependent free data in Psi_1 coordinates"""
    m1, rep1 = model(kind, 1)
    ms, reps = model(kind, SIGMA)
    Mp1, _, par, tdeg, names, Om = matrices(m1)
    Mps, _, _, _, names_s, _ = matrices(ms)
    assert names == names_s
    n, nf = len(names), len(names) // 2
    tw, untw = {xi1: 0, xi2: 1}, {xi1: 0, xi2: 0}
    M1, M01 = ex(Mp1.subs(tw)), ex(Mp1.subs(untw))
    Ms, M0s = ex(Mps.subs(tw)), ex(Mps.subs(untw))
    T = shift_matrix(ms, reps, rep1) if kind == "vector" else sp.eye(n)
    Ti = ex(2 * sp.eye(n) - T)                       # T = 1 + N, N^2 = 0
    assert zero(T * Ti - sp.eye(n))
    Gsh = sp.zeros(n)
    Gsh[nf:, :nf] = (Q2 * block_inverse(M0s[:nf, nf:])).applyfunc(sp.cancel)
    G = ex(Ti * Gsh * T)
    Delta = ex(M1 - M01)
    out = dict(M=M1, M0=M01, Delta=Delta, Gs=G, T=T, names=names, par=par, Om=Om)
    if check:
        negative = {q: -q for q in Q}
        parity = sp.diag(*[(-1) ** p for p in par])
        G1 = G.subs(SIGMA, 1)
        GdG = ex(G * Delta * G)
        X = ex(Delta * G + G * Delta)
        chk = {
            "T_conjugates_twisted_M": zero(Ti * Ms * T - M1),
            "T_conjugates_untwisted_M": zero(Ti * M0s * T - M01),
            "G_polynomial": all(not sp.denom(sp.cancel(x)).free_symbols & set(Q) for x in G),
            "M0_G_Laplacian": zero(M01 * G + G * M01 - Q2 * sp.eye(n)),
            "G_square_zero": zero(G * G),
            "G_BV_self_adjoint": zero(G.T * Om + parity * Om * G.subs(negative, simultaneous=True)),
            "Delta_square_zero": zero(Delta * Delta),
            "Delta_anticommutes_M0": zero(Delta * M01 + M01 * Delta),
            "commutator_Delta_G_has_factor_sigma_minus_1": zero(X.subs(SIGMA, 1)),
            "chain_G_Delta_G_Delta_G_zero": zero(GdG * Delta * G),
            "M_tw_G_Laplacian_at_sigma_1": zero((M1 * G + G * M1 - Q2 * sp.eye(n)).subs(SIGMA, 1)),
        }
        out["checks"] = chk
        out["G1"] = G1
        out["GdG"] = GdG
        out["X"] = X
    return out


def entries(Mx, names, rows=None):
    res = []
    for i in range(Mx.shape[0]):
        for j in range(Mx.shape[1]):
            if Mx[i, j] != 0 and (rows is None or names[i] in rows or names[j] in rows):
                res.append([names[j], "->", names[i], str(sp.factor(Mx[i, j]))])
    return res


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "stage24"))
    sys.path.insert(0, str(ROOT / "stage23"))
    import q1_pairs as QP
    report = {}
    for kind in ("vector", "chiral"):
        d = data(kind)
        G0 = QP.DATA[kind]["G0"]
        d["checks"]["G_at_sigma_1_equals_stage24_G0"] = zero(d["G1"] - G0)
        d["checks"]["M_equals_engine_M"] = zero(d["M"] - QP.DATA[kind]["M"])
        names = d["names"]
        report[kind] = {"checks": d["checks"],
                        "G_sigma_entries (column -> row)": entries(d["Gs"], names),
                        "Delta_entries": entries(d["Delta"], names),
                        "G_Delta_G_entries": entries(d["GdG"], names),
                        "[Delta,G]_entries": entries(d["X"], names),
                        "T_entries": entries(d["T"] - sp.eye(len(names)), names)}
        print(kind, json.dumps(d["checks"]), flush=True)
    (Path(__file__).resolve().parent / "out" / "sigma_free.json").write_text(json.dumps(report, indent=1) + "\n")
    assert all(all(r["checks"].values()) for r in report.values())
