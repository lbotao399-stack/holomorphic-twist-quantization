"""Check 3: eq:all-16-general (manuscript conventions: [t_A,t_B] = i C^C_AB t_C, kappa_AB = delta_AB, Hermitian t)
for (phibar_I(x'), fhat_B(x'')) contracted with an invariant eta^{IB}, at coincident points.
Writes both kernel terms as multiples of the single structure (d_{+a} c^E)(d_+^a phibar_E) and the gaugino reading
d_{+a} c -> -2 lambdabar_a, using X_a Y^a = -X^a Y_a (eps^{12} = +1 convention irrelevant: only the antisymmetry)."""
import json
import numpy as np
# su(2) and su(3) adjoint in manuscript conventions
def su_gens(N):
    ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k
        ts.append(m / np.sqrt(2 * k * (k + 1)))
    return np.array(ts)          # tr t_a t_b = delta_ab / 2
out = {}
for N in (2, 3):
    t = su_gens(N)
    # kappa_AB = 2 tr(t_A t_B) = delta_AB ; C^C_AB from [t_A,t_B] = i C^C_AB t_C
    C = np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("bij,ajk,cki->abc", t, t, t)
    C = (-2j * C).real            # C_{ABC} = -2i tr([t_A,t_B] t_C)
    chk = np.einsum("aij,bjk->abik", t, t) - np.einsum("bij,ajk->abik", t, t) - 1j * np.einsum("abc,cik->abik", C, t)
    assert np.abs(chk).max() < 1e-12
    # C[A, B, C] = C^C_{AB} (upper index last in the array).  Adjoint: (t_A)^B_C = -i C^B_{CA}... fixed by the check:
    Tad = np.array([-1j * C[a] for a in range(len(t))])          # Tad[A][B, C] = -i C[A, B, C] = -i C^C_{AB}
    chk = np.einsum("aij,bjk->abik", Tad, Tad) - np.einsum("bij,ajk->abik", Tad, Tad) - 1j * np.einsum("abc,cik->abik", C, Tad)
    assert np.abs(chk).max() < 1e-12, "adjoint rep"
    C2 = np.einsum("acd,bcd->ab", C, C)[0, 0]
    # invariant eta^{IB}: phibar_I in R* (R = adjoint): eta = kappa = delta
    # term1: -4 (t_E)^L_I (t_B)^K_L  (d c^E|x1)(d phibar_K|x2)   -> coefficient matrix [E, K]
    t1 = -4 * np.einsum("eli,ikl->ek", Tad, Tad)     # sum over I = B (eta = delta): (t_E)^L_I (t_I)^K_L
    # term2: +4i (t_F)^K_I C^F_{BE}  (d phibar_K|x1)(d c^E|x2)  -> [E, K]
    t2 = 4j * np.einsum("fki,ief->ek", Tad, C)       # C^F_{BE} = C[B, E, F], B = I
    # (d_{+a} phibar_K)(d_+^a c^E) = -(d_{+a} c^E)(d_+^a phibar_K)   (eps antisymmetry, both factors commuting)
    tot = t1 - t2
    out[f"su{N}"] = dict(C2=float(C2), term1_over_C2=complex(t1[0, 0] / C2).real, term2_over_C2_before_reorder=complex(t2[0, 0] / C2).real,
                         total_coefficient_of_dc_dphibar_over_C2=complex(tot[0, 0] / C2).real,
                         offdiag=float(np.abs(tot - tot[0, 0] * np.eye(len(t))).max()))
    # s_1 = (1/32 pi^2) * (1/2) * tot (d_{+a} c^E)(d_+^a phibar_E);  d c -> -2 lambdabar:
    #     s_1 = -(tot/2) / (32 pi^2) * lambdabar_a d_+^a phibar  =  [-(tot/C2)/64] * (g^2 C2 / pi^2) ...
    a = complex(tot[0, 0] / C2).real
    out[f"su{N}"]["s1_coefficient_of_(gC2/4pi^2)_lambdabar_a(d_+^a phibar)"] = -a / 8
    print(N, out[f"su{N}"])
json.dump(out, open("out/t3_kernel_fhat_phib.json", "w"), indent=1)
