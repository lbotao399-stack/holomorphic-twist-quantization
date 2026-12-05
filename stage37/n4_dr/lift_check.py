"""Lift dependence of the B_V coefficient in dimensional reduction, explained as a finite renormalization.

The SO(E)-covariant lift K_E = sum_{M in W + eps} A_M A_M differs from the lift K_W built from the six scalars by
the evanescent operator sum_eps A_eps A_eps.  q1_fierz.py gives Q_1(xi0) Q_0(xi') K = 6 B_V (lift W) and 5 B_V
(lift E).  In minimal subtraction the renormalized evanescent operators are finite, e(X) := [X_E - X_W]_R, and
    Q_1^E - Q_1^W = Q_0(xi0) e(Omega') - e(Q_0(xi0) Omega')            (a coboundary, law (b)).
Two-gaugino projection: e(Q_0 Omega') receives
    E_ll  = 2 sum_eps (xi0 G_eps lam)(xi' G_eps lam)                    (eps-scalar exchange),
    E_AdA = -2 sum_{eps,eps'} A_eps d_mu A_eps' (xi' G_eps G^mu G^eps' xi0)  (fermion line between the letters),
and e(Omega') = [2 sum_eps A_eps (xi' G_eps lam)]_R.  Each finite part is -d/dD of a residue proportional to
n_eps = 4 - D whose coefficient equals the residue with one explicit internal direction K playing eps (the formal
Gamma_11 rule reduces G_K X G_K and G_eps X G_eps identically); hence [E]_R = 2 x (engine D=4 value).
Dugan-Grinstein renormalization (evanescent operators renormalized to zero) removes e and restores the lift-W value.
"""
import json
import numpy as np
from cliff10 import SIG, SIGB, w1_pair
import engine as E
from q1_fierz import BV, image_basis, decompose, asym

np.seterr(all="ignore")
K = 4


def op_LL(xi0, xip, nadj):
    a = xi0 @ SIGB[K]
    b = xip @ SIGB[K]
    def fn(moms):
        return 2 * np.einsum("cd,x,y->cxdy", np.eye(nadj), a, b).astype(complex)
    return E.Term("E_ll", ["L", "L"], fn)


def op_AdA(xi0, xip, nadj):
    c = np.array([xip @ SIGB[K] @ SIG[mu] @ SIGB[K] @ xi0 for mu in range(4)])
    def fn(moms):
        p2 = np.asarray(moms[1], dtype=complex)
        val = -2 * np.sum(c * 1j * p2)
        T = np.zeros((nadj, 10, nadj, 10), dtype=complex)
        for a in range(nadj):
            T[a, K, a, K] = val
        return T
    return E.Term("E_AdA", ["A", "A"], fn)


def op_AL(xip, nadj):
    b = xip @ SIGB[K]
    def fn(moms):
        T = np.zeros((nadj, 10, nadj, 16), dtype=complex)
        for a in range(nadj):
            T[a, K, a, :] = 2 * b
        return T
    return E.Term("E_AL", ["A", "L"], fn)


def ll_matrix(res, terms, nadj, N):
    tot = sum(res.values())
    X = np.einsum("cxcy->xy", tot) / nadj / N
    return asym(X)


def run():
    f, N = E.su2()
    nadj = 3
    xi0, xip, _, _ = w1_pair(+1)
    Bv = BV(xi0, xip)
    Im = image_basis(xi0)
    rep = {}
    # E_ll : eps-scalar exchange only (vertices restricted to component K)
    t1 = [op_LL(xi0, xip, nadj), E.V_LLA(f, comps=[K]), E.V_LLA(f, comps=[K])]
    G = 0.5 * ll_matrix(E.residue(t1, ["L", "L"]), t1, nadj, N)
    # E_AdA : letters A_K, A_K into two Yukawa vertices
    t2 = [op_AdA(xi0, xip, nadj), E.V_LLA(f), E.V_LLA(f)]
    Gp = 0.5 * ll_matrix(E.residue(t2, ["L", "L"]), t2, nadj, N)
    eQ = 2 * (G + Gp)
    cG, rG, _ = decompose(2 * G, Bv, Im)
    cGp, rGp, _ = decompose(2 * Gp, Bv, Im)
    rep["[E_ll]_R on B_V (mod image), residual"] = [complex(cG).real, rG]
    rep["[E_AdA]_R on B_V (mod image), residual"] = [complex(cGp).real, rGp]
    # e(Omega'): outputs A_M lambda, M != K
    eO = 0
    for t3, pref in [([op_AL(xip, nadj), E.V_LLA(f), E.V_LLA(f)], 0.5), ([op_AL(xip, nadj), E.V_AAA(f), E.V_LLA(f)], 1.0)]:
        res3 = E.residue(t3, ["A", "L"])
        tot = 0
        for ext, v in res3.items():
            kinds = [t3[e[0]].kinds[e[1]] for e in ext]
            if kinds == ["L", "A"]:
                v = np.transpose(v, (2, 3, 0, 1))
            tot = tot + v
        eO = eO + 2 * pref * np.einsum("cMcx->Mx", tot) / nadj / N  # [M, x]: A_M lambda_x
    eO[K, :] = 0  # the eps-output is evanescent
    rep["e(Omega') gauge-field components max"] = float(np.abs(eO[:4]).max())
    rep["e(Omega') scalar components max"] = float(np.abs(eO[4:]).max())
    # Q_0(xi0) e(Omega') on two gauginos: A_M lam_x -> (xi0 sigb_M lam) lam_x
    Qe = np.zeros((16, 16), dtype=complex)
    for M in range(10):
        Qe += np.outer(xi0 @ SIGB[M], eO[M])
    Qe = asym(Qe)
    cQe, rQe, _ = decompose(Qe, Bv, Im)
    rep["Q_0 e(Omega') on B_V"] = [complex(cQe).real, rQe]
    shift = complex(cQe - (cG + cGp)).real
    rep["predicted shift Q_1^E - Q_1^W on B_V"] = shift
    rep["computed shift (q1_fierz: 5 - 6)"] = -1.0
    rep["agree"] = abs(shift + 1.0) < 1e-8
    return rep


if __name__ == "__main__":
    rep = run()
    print(json.dumps(rep, indent=1))
    json.dump(rep, open("out/lift_check.json", "w"), indent=1)
