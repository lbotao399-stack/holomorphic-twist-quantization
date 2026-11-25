#!/usr/bin/env python3
"""Reconstruct the manuscript free BV action in its displayed conventions.

No fitted coefficients or alternative normalization.  The inputs are exactly
eqs. (sigma-def), (L-vec), (L-mat), (L-bv-xi), and Psi_xi=c'(partial.V+iD).
The stage1 quadratic-polynomial machinery uses the opposite antibracket; we
therefore feed it minus the displayed physical action, making its derivation
equal to the manuscript's flipped {S,-}.  Its momentum variables q1,...,q4
are, in this script only, the components q_0,q_1,q_2,q_3 respectively.
"""
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage1"))
from bvlin import Alg, Fld, ZERO, new_field, lag, Q, I, s1, s2, s3, one
from models import Model, matrices, xi1, xi2
from linalg import block_inverse

SIG = [-I * one, s1, s2, s3]
SIGB = [-I * one, -s1, -s2, -s3]
EPS_UP = sp.Matrix([[0, 1], [-1, 0]])
EPS_DOWN = -EPS_UP
XI = sp.Matrix([xi1, xi2])
XI_LOWER = EPS_DOWN * XI


def zero(matrix):
    return all(sp.expand(x) == 0 for x in matrix)


def ex(matrix):
    return matrix.applyfunc(sp.expand)


def model(kind):
    m = Model()
    m.alg = alg = Alg()
    m.reg = {}

    def add(name, parity, tdeg):
        field, antifield, ids = new_field(alg, name, parity)
        m.reg[name] = field, antifield, ids, tdeg
        return field, antifield

    S = {}
    R = {}
    if kind == "chiral":
        phi, phis = add("phi", 0, 0)
        psi, psis = zip(*[add(name, 1, 1) for name in ("psi_+", "psi_-")])
        F, Fs = add("F", 0, 2)
        phib, phibs = add("bar_phi", 0, 0)
        psib, psibs = zip(*[add(name, 1, -1) for name in ("bar_psi_dot+", "bar_psi_dot-")])
        Fb, Fbs = add("bar_F", 0, -2)
        for mu in range(4):
            S = alg.qadd(S, alg.qscale(-1, lag(alg, phib.d(mu), phi.d(mu))))
            for da in range(2):
                for b in range(2):
                    S = alg.qadd(S, alg.qscale(I * SIGB[mu][da, b], lag(alg, psib[da], psi[b].d(mu))))
        S = alg.qadd(S, lag(alg, Fb, F))
        R["phi"] = (-I * sp.sqrt(2)) * (xi1 * psi[0] + xi2 * psi[1])
        for a, name in enumerate(("psi_+", "psi_-")):
            R[name] = (-I * sp.sqrt(2) * XI_LOWER[a]) * F
        R["F"] = R["bar_phi"] = ZERO
        for da, name in enumerate(("bar_psi_dot+", "bar_psi_dot-")):
            value = ZERO
            for mu in range(4):
                for b in range(2):
                    value = value + (sp.sqrt(2) * SIG[mu][b, da] * XI[b]) * phib.d(mu)
            R[name] = value
        value = ZERO
        for mu in range(4):
            for b in range(2):
                for da in range(2):
                    for dc in range(2):
                        value = value + (-sp.sqrt(2) * XI[b] * SIG[mu][b, da] * EPS_UP[da, dc]) * psib[dc].d(mu)
        R["bar_F"] = value
    elif kind == "vector":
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
    else:
        raise ValueError(kind)
    for name, (field, antifield, ids, tdeg) in m.reg.items():
        S = alg.qadd(S, lag(alg, R[name], antifield))
    if kind == "vector":
        gauge = I * D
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
    return m


def run(kind):
    m = model(kind)
    Mp, Mm, par, tdeg, names, Om = matrices(m)
    chosen = {xi1: 0, xi2: 1}
    M = ex(Mp.subs(chosen))
    Mc = M.subs({q: 0 for q in Q})
    h = Mc.pinv().applyfunc(sp.simplify)
    n, nf = len(names), len(names) // 2
    untwisted = ex(Mp.subs({xi1: 0, xi2: 0}))
    scalar_laplacian = sum(q ** 2 for q in Q)
    G = sp.zeros(n)
    G[nf:, :nf] = (scalar_laplacian * block_inverse(untwisted[:nf, nf:])).applyfunc(sp.cancel)
    eta = ex(M - Mc)
    pi0 = ex(sp.eye(n) - Mc * h - h * Mc)
    A, term, nterms = sp.zeros(n), eta, 0
    while not zero(term):
        A = ex(A + term)
        term = ex(-eta * h * term)
        nterms += 1
        assert nterms < 8
    hp = ex(h - h * A * h)
    cols = pi0.columnspace()
    cols.sort(key=lambda c: min(tdeg[i] for i in range(n) if c[i] != 0))
    iota0 = sp.Matrix.hstack(*cols)
    pi = ex(iota0.pinv() * pi0)
    iota = ex((sp.eye(n) - h * A) * iota0)
    pi = ex(pi * (sp.eye(n) - A * h))
    Pi = ex(iota * pi)
    DH = ex(pi * M * iota)
    a = ex(pi * G * iota)
    GH = ex(iota * a * pi)
    Gsplit = ex(GH + scalar_laplacian * hp)
    Gmid = ex(Pi * G * Pi + (sp.eye(n) - Pi) * G * (sp.eye(n) - Pi))
    negative = {q: -q for q in Q}
    parity = sp.diag(*[(-1) ** p for p in par])
    OmH = ex(iota.T * Om * iota.subs(negative, simultaneous=True))
    # q variables are q_0,q_1,q_2,q_3.  These are precisely the manuscript's
    # Fourier symbols k_{-dot+}=i q_1-q_2 and k_{-dot-}=q_0-i q_3.
    A1, A2 = -DH.diff(Q[2]), DH.diff(Q[0])
    exterior_columns = None
    for j in range(8):
        e_j = sp.eye(8)[:, j]
        for k in range(j + 1, 8):
            e_k = sp.eye(8)[:, k]
            basis = sp.Matrix.hstack(e_j, A1 * e_j, A2 * e_j, A1 * A2 * e_j,
                                    e_k, A1 * e_k, A2 * e_k, A1 * A2 * e_k)
            if basis.det() != 0:
                exterior_columns = [j, k]
                break
        if exterior_columns is not None:
            break
    t = sp.Symbol("t")
    paths = {}
    for label, left, right in (("standard_to_mid", G, Gmid), ("mid_to_split", Gmid, Gsplit)):
        path = ex((1 - t) * left + t * right)
        paths[label] = {
            "square_zero_all_t": zero(path * path),
            "Laplacian_all_t": zero(M * path + path * M - scalar_laplacian * sp.eye(n)),
            "BV_adjoint_all_t": zero(path.T * Om + parity * Om * path.subs(negative, simultaneous=True))}
    result = {"coordinates": names,
              "linear_CME_all_chiral_ghosts": zero(Mp * Mp),
              "chosen_free_differential_square_zero": zero(M * M),
              "h_nonzero_entries": {names[j]: [[names[i], str(h[i, j])] for i in range(h.rows) if h[i, j] != 0]
                                    for j in range(h.cols) if any(h[:, j])}}
    result.update({
        "momentum_scope": "all four independent q_0,q_1,q_2,q_3, no numerical substitutions",
        "HPL_terms": nterms,
        "standard_gauge_polynomial": all(sp.denom(sp.cancel(x)) == 1 or not sp.denom(sp.cancel(x)).free_symbols for x in G),
        "standard_gauge_commutes_with_chiral_twist": zero((M - untwisted) * G + G * (M - untwisted)),
        "standard_gauge_square_zero": zero(G * G),
        "standard_gauge_Laplacian": zero(M * G + G * M - scalar_laplacian * sp.eye(n)),
        "h_unchanged_by_HPL": zero(hp - h),
        "SDR": zero(M * hp + hp * M - sp.eye(n) + Pi),
        "h_square_zero": zero(hp * hp),
        "side_conditions": zero(hp * iota) and zero(pi * hp),
        "pi_iota_identity": zero(pi * iota - sp.eye(8)),
        "chain_maps": zero(M * iota - iota * DH) and zero(pi * M - DH * pi),
        "projector_BV_self_adjoint": zero(Pi.T * Om - Om * Pi.subs(negative, simultaneous=True)),
        "h_BV_self_adjoint": zero(hp.T * Om + parity * Om * hp.subs(negative, simultaneous=True)),
        "induced_BV_pairing_constant": all(not x.free_symbols for x in OmH),
        "induced_BV_pairing_nondegenerate": OmH.det() != 0,
        "Dolbeault_momentum_dependence": zero(DH - (I * Q[1] - Q[2]) * A1 - (Q[0] - I * Q[3]) * A2),
        "Dolbeault_exterior_relations": zero(A1 * A1) and zero(A2 * A2) and zero(A1 * A2 + A2 * A1),
        "two_free_rank_one_exterior_modules": exterior_columns is not None,
        "exterior_generating_columns": exterior_columns,
        "compressed_gauge_square_zero": zero(a * a),
        "compressed_gauge_Laplacian": zero(DH * a + a * DH - scalar_laplacian * sp.eye(8)),
        "compressed_gauge_holomorphic_momentum_dependence": zero(a - (Q[0] + I * Q[3]) * a.diff(Q[0]) - (I * Q[1] + Q[2]) * a.diff(Q[2])),
        "split_gauge_square_zero": zero(Gsplit * Gsplit),
        "split_gauge_Laplacian": zero(M * Gsplit + Gsplit * M - scalar_laplacian * sp.eye(n)),
        "paths": paths,
    })
    if kind == "chiral":
        generator = sp.zeros(n)
        generator[1, 1], generator[15, 1] = 1, I * sp.sqrt(2)
        generator[1, 15], generator[15, 15] = I / sp.sqrt(2), -1
        generator[7, 7], generator[9, 7] = 1, I * sp.sqrt(2)
        generator[7, 9], generator[9, 9] = I / sp.sqrt(2), -1
        change = ex(sp.eye(n) + (t - sp.Rational(2, 3)) * generator)
        inverse = ex(sp.eye(n) - (t - sp.Rational(2, 3)) * generator)
        ht = h.copy()
        ht[1, 3], ht[15, 3] = -I * t / sp.sqrt(2), -(1 - t)
        ht[11, 7], ht[11, 9] = -(1 - t), I * t / sp.sqrt(2)
        it, pt = ex(change * iota), ex(pi * inverse)
        gt = ex(it * a * pt + scalar_laplacian * ht)
        family = {
            "generator_square_zero": zero(generator * generator),
            "generator_commutes_with_full_M": zero(M * generator - generator * M),
            "local_constant_canonical_change": zero(change.T * Om * change - Om),
            "h_intertwining": zero(change * h - ht * change),
            "full_momentum_SDR_all_t": zero(M * ht + ht * M - sp.eye(n) + it * pt),
            "annihilation_all_t": zero(ht * it) and zero(pt * ht),
            "gauge_intertwining": zero(change * Gsplit - gt * change),
            "gauge_square_zero_all_t": zero(gt * gt),
            "gauge_Laplacian_all_t": zero(M * gt + gt * M - scalar_laplacian * sp.eye(n)),
            "manuscript_endpoint_two_thirds": zero(ht.subs(t, sp.Rational(2, 3)) - h),
        }
        result["chiral_constant_canonical_family"] = family
    result["all_boolean_checks_pass"] = all(v for v in result.values() if isinstance(v, bool)) and all(all(x.values()) for x in paths.values())
    if kind == "chiral":
        result["all_boolean_checks_pass"] = result["all_boolean_checks_pass"] and all(family.values())
    print(kind, json.dumps(result, indent=2), flush=True)
    return result


def main():
    result = {kind: run(kind) for kind in ("chiral", "vector")}
    output = ROOT / "stage22" / "homotopy-bridge-manuscript.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    assert all(x["all_boolean_checks_pass"] for x in result.values()), "a direct manuscript free identity failed; inspect the JSON"


if __name__ == "__main__":
    main()
