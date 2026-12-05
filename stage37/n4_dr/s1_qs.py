"""{Q,S} = D + M + R at order hbar on the scalar bilinears, in dimensional reduction.

Special supersymmetry with the conformal Killing spinor eps(x) = x^mu sig_mu eta (eta in S^-):
    delta_eta A_M = eps^T sigb_M lambda,  delta_eta lambda = -1/2 F_MN Sigma_+^MN eps + kappa A_I sig^I eta,  kappa = 2
(kappa fixed by D = 4 superconformal invariance, checked below).  In D dimensions
    delta_eta S_E = (x-moment of the Fierz vertex) + (4-D) N(eta),   N(eta) = -1/2 int F_MN lambda^T Sigma_-^MN eta,
because sum_{rho in QDS} sigb^rho Sigma_+^MN sig_rho = (c_MN + D - 4) Sigma_-^MN with c = 0, 2, 4.
Ward identity: S_1 O = -R_{N.O}(4) (residue of the one-loop graphs with one N vertex, coefficient +1);
D_1 O = -2 R_O(4).  The Fierz moment does not contribute on Q_0(xi) K_T (its residue is momentum independent).

Result (Feynman gauge): the graphs of N(eta) through the pair (phi_m, lambda) of Q_0(xi) O_T give
    S_1(eta) Q_0(xi) O_T = 1/2 (xi,eta) D_1 O_T   with the COMPLETE D_1 (24 for K, 0 for the 20'),
self-energies included, while the pair kernels alone would give 16 and -8 (recorded as a non-satisfied comparison).
(xi,eta) is fixed by the classical closure S_0 Q_0 K = 1/2 (xi,eta) D_0 K, D_0 K = 4K, i.e. (xi,eta) = 2 xi^T eta.
The residue of N(eta) on the elementary (lambda, A) function is not zero (ob_eta.py); the restoring counterterm
along eta is not constructed here.
"""
import json
import numpy as np
from cliff10 import SIG, SIGB, SigPlus, w1_pair
import engine as E

np.seterr(all="ignore")
ST, W = range(4), range(4, 10)


def Sm(M, N):
    return 0.5 * (SIGB[M] @ SIG[N] - SIGB[N] @ SIG[M])


def check_kappa(kappa=2.0):
    """Free part of delta_eta S_E at D=4 with the derivative on eps: Term2 + Term3 = 0."""
    worst = 0.0
    for r in ST:
        for N in range(10):
            c = 0 if N in ST else 2
            X2 = c * Sm(r, N) if N != r else 0 * Sm(r, N)
            X3 = -kappa * (SIGB[r] @ SIG[N]) if N in W else 0
            worst = max(worst, float(np.abs(X2 + X3).max()))
    return worst


def sandwich_coeffs():
    out = {}
    for (M, N), lab in [((0, 1), "4S x 4S"), ((0, 5), "4S x W"), ((5, 6), "W x W")]:
        L = sum(SIGB[r] @ SigPlus(M, N) @ SIG[r] for r in ST)
        c = np.vdot(Sm(M, N).ravel(), L.ravel()) / np.vdot(Sm(M, N).ravel(), Sm(M, N).ravel())
        out[lab] = float(np.real(c))
    return out


SM = np.array([[Sm(M, N) for N in range(10)] for M in range(10)])  # (10,10,16,16)


def N2(f, eta):
    """-(d_M A^a_N) lambda^a^T Sigma_-^MN eta ; slots (A^a_N, lambda^a)."""
    nadj = f.shape[0]
    SE = np.einsum("MNxy,y->MNx", SM, eta)
    def fn(moms):
        p = np.zeros(10, dtype=complex)
        p[:4] = np.asarray(moms[0], dtype=complex)
        T = np.einsum("ab,M,MNx->aNbx", np.eye(nadj), 1j * p, SE)
        return -T
    return E.Term("N2", ["A", "L"], fn)


def N3(f, eta, g=1.0):
    """-1/2 g f^{abc} A^b_M A^c_N lambda^a^T Sigma_-^MN eta ; slots (A^b_M, A^c_N, lambda^a)."""
    SE = np.einsum("MNxy,y->MNx", SM, eta)
    def fn(moms):
        return -0.5 * g * np.einsum("abc,MNx->bMcNax", f, SE)
    return E.Term("N3", ["A", "A", "L"], fn)


def scalar_block(tot, nadj):
    tot = 0.5 * (tot + np.transpose(tot, (2, 3, 0, 1)))
    X = np.einsum("aKaL->KL", tot) / nadj
    return X


def run():
    rep = {"kappa=2 residual": check_kappa(2.0), "kappa=1 residual (control)": check_kappa(1.0),
           "sandwich c_MN at D=4": sandwich_coeffs()}
    f, N = E.su2()
    nadj = 3
    xi0, xip, _, _ = w1_pair(+1)
    rng = np.random.default_rng(11)
    eta = rng.normal(size=16)
    xe = complex(xi0 @ eta)
    rep["xi^T eta"] = str(xe)
    pairing = 2 * xe  # (xi, eta) from S_0 Q_0 K = 4 K xi^T eta = 1/2 (xi,eta) D_0 K
    Tk = np.zeros((10, 10)); Tk[4:, 4:] = np.eye(6)
    T20 = np.zeros((10, 10)); T20[4, 4], T20[5, 5] = 1, -1
    T20b = np.zeros((10, 10)); T20b[4, 6] = T20b[6, 4] = 1
    sets = [("N3,LLA", lambda f, eta, O: [N3(f, eta), O, E.V_LLA(f)], 1.0),
            ("N3,AAA", lambda f, eta, O: [N3(f, eta), O, E.V_AAA(f)], 1.0),
            ("N2,AAAA", lambda f, eta, O: [N2(f, eta), O, E.V_AAAA(f)], 1.0),
            ("N2,LLA,AAA", lambda f, eta, O: [N2(f, eta), O, E.V_LLA(f), E.V_AAA(f)], 1.0),
            ("N2,AAA,AAA", lambda f, eta, O: [N2(f, eta), O, E.V_AAA(f), E.V_AAA(f)], 0.5),
            ("N2,LLA,LLA", lambda f, eta, O: [N2(f, eta), O, E.V_LLA(f), E.V_LLA(f)], 0.5)]
    D1_2body = {"K": 16.0, "20a": -8.0, "20b": -8.0}   # pair kernels only (d1_scalar: gluon + quartic)
    D1_full = {"K": 24.0, "20a": 0.0, "20b": 0.0}      # self-energies included
    for name, T in [("K", Tk), ("20a", T20), ("20b", T20b)]:
        O = E.op_AL(T, xi0, nadj, factor=2.0)
        per = {}
        total = np.zeros((10, 10), dtype=complex)
        gauge_out = np.zeros((10, 10), dtype=complex)
        for lab, mk, pref in sets:
            res = E.residue(mk(f, eta, O), ["A", "A"])
            tot = pref * sum(res.values()) if res else np.zeros((nadj, 10, nadj, 10))
            X = scalar_block(tot, nadj) / N
            S1 = -2 * X  # S_1 = -R(4), R = 2 x (1/eps coefficient)
            per[lab] = np.round(S1[4:, 4:].real, 6).tolist()
            total += S1
        target = pairing * 0.5 * D1_full[name] * T  # 1/2 (xi,eta) D_1 O_T, complete D_1
        target2 = pairing * 0.5 * D1_2body[name] * T
        rep[name] = {
            "S1 (two-body N(eta) graphs) / (xi^T eta), on O_T": complex(np.vdot(T[4:, 4:].ravel(), total[4:, 4:].ravel()) / np.vdot(T[4:, 4:].ravel(), T[4:, 4:].ravel()) / xe).real,
            "target 1/2 (xi,eta) D_1 / (xi^T eta) = D_1": D1_full[name],
            "max_diff vs 1/2(xi,eta) D_1 (complete)": float(np.abs(total[4:, 4:] - target[4:, 4:]).max()),
            "max_diff vs 1/2(xi,eta) D_1^{pair kernels only} (not satisfied)": float(np.abs(total[4:, 4:] - target2[4:, 4:]).max()),
            "residual off the O_T direction": float(np.abs(total[4:, 4:] - np.vdot(T[4:, 4:].ravel(), total[4:, 4:].ravel()) / np.vdot(T[4:, 4:].ravel(), T[4:, 4:].ravel()) * T[4:, 4:]).max()),
            "gauge_field_output_max": float(np.abs(total[:4, :4]).max()),
            "per_graph_family": per,
        }
    return rep


if __name__ == "__main__":
    rep = run()
    print(json.dumps({k: (v if not isinstance(v, dict) or k in ("sandwich c_MN at D=4",) else {kk: vv for kk, vv in v.items() if kk != "per_graph_family"}) for k, v in rep.items()}, indent=1))
    json.dump(rep, open("out/s1_qs.json", "w"), indent=1)
