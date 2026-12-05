"""D_1 on all 96 gauge-invariant two-letter operators A^a_I lambda^a_beta (weight 5/2), dimensional reduction,
and the check [D_1, Q_0] = 0 on the descendants of the scalar bilinears.

D_1 = -4 c_total,  c_total = (pair kernel, operator form relative to tree) + 1/2 (pi_A + pi_lambda) per operator,
with pi the self-energy pole coefficients (propagator = (1 + pi/eps)/K), all in units g^2 N / 16 pi^2 per 1/eps.
Expected spectrum: 24 (x16: the Konishi descendants, 4bar+4 of SU(4) times 2 spin states)
and 0 (x80: the 20' descendants).
"""
import json
import numpy as np
from cliff10 import SIG, SIGB, w1_pair, q_subspaces
import engine as E

np.seterr(all="ignore")
W = list(range(4, 10))


def self_energies(f, N, xi_gf=1.0):
    p = np.array([0.3, -0.7, 0.4, 0.5])
    emf = lambda ext: {ext[0]: p, ext[1]: -p}
    out = {}
    # scalar: gauge loop + fermion loop
    resA = E.residue_ext([E.V_AAA(f), E.V_AAA(f)], ["A", "A"], emf, xi_gf=xi_gf, nroot=12, design=E.DESIGN24)
    resF = E.residue_ext([E.V_LLA(f), E.V_LLA(f)], ["A", "A"], emf, xi_gf=xi_gf, nroot=12, design=E.DESIGN24)
    nadj = f.shape[0]
    def scal(res):
        tot = 0.5 * sum(res.values())
        tot = 0.5 * (tot + np.transpose(tot, (2, 3, 0, 1)))
        X = np.einsum("aKaL->KL", tot) / nadj / N
        return complex(X[4, 4])
    mA = (scal(resA) + scal(resF)) / (p @ p)
    out["scalar: m (gauge loop)"] = (scal(resA) / (p @ p)).real
    out["scalar: m (fermion loop)"] = (scal(resF) / (p @ p)).real
    out["pi_A"] = (2 * mA).real
    # gaugino: SE_op = s (i sigb.p) ; pi_lambda = -2 s
    resL = E.residue_ext([E.V_LLA(f), E.V_LLA(f)], ["L", "L"], emf, xi_gf=xi_gf, nroot=12, design=E.DESIGN24)
    tot = 0.5 * sum(resL.values())
    S = np.einsum("axay->xy", tot) / nadj / N
    ref = 1j * np.einsum("M,Mxy->xy", np.concatenate([p, np.zeros(6)]), SIGB)
    s = np.vdot(ref.ravel(), S.ravel()) / np.vdot(ref.ravel(), ref.ravel())
    out["gaugino: s"] = complex(s).real
    out["gaugino: residual of s*(i sigb.p) fit"] = float(np.abs(S - s * ref).max())
    out["pi_lambda"] = (-2 * s).real
    return out


def pair_kernel(f, N, xi_gf=1.0):
    """Column by column: input A_P lambda_y (P scalar, y spinor index), output A_M lambda_x."""
    nadj = f.shape[0]
    K = np.zeros((10, 16, 10, 16), dtype=complex)  # [M, x | P, y]
    V3, VL1, VL2 = E.V_AAA(f), E.V_LLA(f), E.V_LLA(f)
    for P in W:
        for y in range(16):
            T = np.zeros((nadj, 10, nadj, 16), dtype=complex)
            for c in range(nadj):
                T[c, P, c, y] = 1.0
            op = E.Term(f"A{P}l{y}", ["A", "L"], lambda moms, T=T: T)
            for terms, pref in [([op, V3, VL1], 1.0), ([op, VL1, VL2], 0.5)]:
                res = E.residue(terms, ["A", "L"], xi_gf=xi_gf, design=E.DESIGN24)
                for ext, v in res.items():
                    kinds = [terms[e[0]].kinds[e[1]] for e in ext]
                    if kinds == ["L", "A"]:
                        v = np.transpose(v, (2, 3, 0, 1))
                    K[:, :, P, y] += pref * np.einsum("aMax->Mx", v) / nadj / N
    return K


def run(xi_gf=1.0):
    f, N = E.su2()
    se = self_energies(f, N, xi_gf)
    K = pair_kernel(f, N, xi_gf)
    rep = {"xi_gf": xi_gf, "self_energies": se}
    # restrict inputs to scalars P in W; outputs: scalars (physical) and gauge fields (must vanish)
    Kin = K[:, :, W, :]  # [M, x, P(6), y]
    rep["gauge_field_output_max"] = float(np.abs(Kin[:4]).max())
    Ks = Kin[W].reshape(96, 96)
    c_tot = Ks + 0.5 * (se["pi_A"] + se["pi_lambda"]) * np.eye(96)
    D1 = -4 * c_tot
    np.save("out/d1_weight52_matrix.npy", D1)
    ev = np.linalg.eigvals(D1)
    evr = np.sort(np.round(ev.real, 6))
    vals, counts = np.unique(evr, return_counts=True)
    rep["D1_spectrum_weight_5/2"] = {str(v): int(c) for v, c in zip(vals, counts)}
    rep["D1_max_imag"] = float(np.abs(ev.imag).max())
    # descendants of K and 20'
    xi0, xip, _, _ = w1_pair(+1)
    Pp, Pm = q_subspaces()
    rng = np.random.default_rng(5)
    for lab, xi in [("Q-type xi", xi0), ("Qbar-type xi", Pm @ rng.normal(size=16))]:
        for name, T in [("K", np.eye(6)), ("20a", np.diag([1, -1, 0, 0, 0, 0])), ("20b", np.eye(6)[[2, 1, 0, 3, 4, 5]] * 0 + np.outer(np.eye(6)[0], np.eye(6)[2]) + np.outer(np.eye(6)[2], np.eye(6)[0]))]:
            v = np.zeros((6, 16), dtype=complex)
            for i, I in enumerate(W):
                for j, J in enumerate(W):
                    v[i] += 2 * T[i, j] * (xi @ SIGB[J])
            v = v.ravel()
            Dv = D1 @ v
            lam = np.vdot(v, Dv) / np.vdot(v, v)
            rep[f"{lab}: D1 Q0 {name} = lambda Q0 {name}, lambda"] = complex(lam).real
            rep[f"{lab}: residual {name}"] = float(np.abs(Dv - lam * v).max())
    # [D_1, S_0] = 0: S_0(eta) maps A_I lam_beta -> 2 A_I A_J (sig^J eta)_beta ; the 24-eigenspace must map into
    # span{K} and the 0-eigenspace into the 20' (traceless symmetric)
    eta = np.random.default_rng(9).normal(size=16)
    S0 = np.zeros((36, 96), dtype=complex)  # output A_I A_J (I,J in W), symmetrised
    for i in range(6):
        for b in range(16):
            for j in range(6):
                c = 2 * (SIG[W[j]] @ eta)[b]
                S0[i * 6 + j, i * 16 + b] += 0.5 * c
                S0[j * 6 + i, i * 16 + b] += 0.5 * c
    w, V = np.linalg.eig(D1)
    E24 = V[:, np.abs(w - 24) < 1e-6]
    E0 = V[:, np.abs(w) < 1e-6]
    Kvec = np.eye(6).ravel() / np.sqrt(6)
    img24 = S0 @ E24
    img0 = S0 @ E0
    rep["[D1,S0]: S0(E_24) component orthogonal to K (must be 0)"] = float(np.abs(img24 - np.outer(Kvec, Kvec @ img24)).max())
    rep["[D1,S0]: S0(E_0) component along K (must be 0)"] = float(np.abs(Kvec @ img0).max())
    rep["[D1,S0]: S0(E_24) along K is non-zero"] = float(np.abs(Kvec @ img24).max())
    return rep


if __name__ == "__main__":
    import sys
    xi = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    rep = run(xi)
    print(json.dumps(rep, indent=1))
    json.dump(rep, open(f"out/d1_weight52_xi{xi:g}.json", "w"), indent=1)
