"""Planar two-site density of D_1 on scalar words, dimensional reduction, from the open-colour pair kernel.

The pair kernel on letters X^a_P Y^b_Q (open colour) is computed by the Wick engine (gluon exchange, quartic
bubble) with SU(2) colour; every graph is of type f f, so the colour tensor is fitted to
    ff  = f^{ace} f^{bde}  (same order: planar weight N/2 on T^c T^d),
    ff' = f^{ade} f^{bce}  (reversed order: planar weight N/2 on T^d T^c),
with zero residual required.  Per link (units g^2 N / 16 pi^2 per 1/eps):
    H = 1/2 (x + y o swap) + 1/2 pi_A,    D_1 density = -4 H,
expected 4 (1 - P + K/2) = -8u (1 - P + K/2) (Minahan-Zarembo); on su(2) words (Z, X) the trace K vanishes.
Heisenberg spectra of the cyclic su(2) states up to length 8 follow from the density.
"""
import itertools
import json
import numpy as np
import engine as E

np.seterr(all="ignore")
W = list(range(4, 10))
PI_A = -2.0


def op_open_colour(nadj):
    def fn(moms):
        return np.einsum("aA,bB,MP,NQ->aMbNABPQ", np.eye(nadj), np.eye(nadj), np.eye(10), np.eye(10)).astype(complex)
    return E.Term("open_AA", ["A", "A"], fn, extra=4)


def run():
    f, N = E.su2()
    nadj = 3
    op = op_open_colour(nadj)
    T = 0
    for terms, pref in [([op, E.V_AAA(f), E.V_AAA(f)], 0.5), ([op, E.V_AAAA(f)], 1.0)]:
        res = E.residue(terms, ["A", "A"], design=E.DESIGN24)
        T = T + pref * sum(res.values())
    # T[c,K,d,L, a,b,P,Q] ; symmetrise the two (bosonic) external slots
    T = 0.5 * (T + np.transpose(T, (2, 3, 0, 1, 4, 5, 6, 7)))
    ff = np.einsum("ace,bde->abcd", f, f)
    ffp = np.einsum("ade,bce->abcd", f, f)
    Bm = np.stack([ff.ravel(), ffp.ravel()], axis=1)
    x = np.zeros((10, 10, 10, 10), dtype=complex)
    y = np.zeros((10, 10, 10, 10), dtype=complex)
    worst = 0.0
    for K, L, P, Q in itertools.product(range(10), repeat=4):
        col = np.transpose(T[:, K, :, L, :, :, P, Q], (2, 3, 0, 1))  # -> [a,b,c,d]
        sol, *_ = np.linalg.lstsq(Bm, col.ravel(), rcond=None)
        worst = max(worst, float(np.abs(Bm @ sol - col.ravel()).max()))
        x[K, L, P, Q], y[K, L, P, Q] = sol
    # planar link operator on V(x)V, V = the six scalars: H[K',L'; P,Q]
    Ws = np.ix_(W, W, W, W)
    xs, ys = x[Ws], y[Ws]
    H = 0.5 * (xs + np.transpose(ys, (1, 0, 2, 3))) + 0.5 * PI_A * np.einsum("KP,LQ->KLPQ", np.eye(6), np.eye(6))
    D = -4 * H.reshape(36, 36)
    one = np.einsum("KP,LQ->KLPQ", np.eye(6), np.eye(6)).reshape(36, 36)
    Pm = np.einsum("KQ,LP->KLPQ", np.eye(6), np.eye(6)).reshape(36, 36)
    Km = np.einsum("KL,PQ->KLPQ", np.eye(6), np.eye(6)).reshape(36, 36)
    target = 4 * (one - Pm + 0.5 * Km)
    rep = {"colour_fit_residual (only ff, ff' structures)": worst,
           "gauge-field outputs from scalar inputs (max)": float(max(np.abs(x[:4][:, :, 4:, 4:]).max(), np.abs(y[:4][:, :, 4:, 4:]).max())),
           "density_minus_4(1-P+K/2)_max": float(np.abs(D - target).max())}
    # decomposition of D on {1, P, K}
    A = np.stack([one.ravel(), Pm.ravel(), Km.ravel()], axis=1)
    coef, *_ = np.linalg.lstsq(A, D.ravel(), rcond=None)
    rep["D_density = a 1 + b P + c K"] = [round(float(c.real), 10) for c in coef]
    # su(2) sector: Z = e4 + i e5, X = e6 + i e7
    z = np.zeros(6, dtype=complex); z[0], z[1] = 1, 1j
    xx = np.zeros(6, dtype=complex); xx[2], xx[3] = 1, 1j
    basis = [np.kron(u, v) for u in (z, xx) for v in (z, xx)]
    Bs = np.stack(basis, axis=1)
    Hs = np.linalg.lstsq(Bs, D @ Bs, rcond=None)[0]
    rep["su(2) density in basis ZZ,ZX,XZ,XX"] = np.round(Hs.real, 10).tolist()
    rep["su(2) density == 4(1-P)"] = bool(np.allclose(Hs, 4 * (np.eye(4) - np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]]))))
    # Heisenberg spectra of cyclic states up to length 8, from the density
    h2 = Hs.real
    spec = {}
    for Lc in range(2, 9):
        dim = 2 ** Lc
        Hc = np.zeros((dim, dim))
        for site in range(Lc):
            nxt = (site + 1) % Lc
            for st in range(dim):
                bits = [(st >> (Lc - 1 - k)) & 1 for k in range(Lc)]
                i_in = bits[site] * 2 + bits[nxt]
                for o in range(4):
                    c = h2[o, i_in]
                    if abs(c) < 1e-12:
                        continue
                    nb = bits.copy()
                    nb[site], nb[nxt] = o // 2, o % 2
                    st2 = sum(b << (Lc - 1 - k) for k, b in enumerate(nb))
                    Hc[st2, st] += c
        # cyclic (zero-momentum) states
        shift = np.zeros((dim, dim))
        for st in range(dim):
            bits = [(st >> (Lc - 1 - k)) & 1 for k in range(Lc)]
            nb = bits[1:] + bits[:1]
            shift[sum(b << (Lc - 1 - k) for k, b in enumerate(nb)), st] = 1
        Pc = sum(np.linalg.matrix_power(shift, k) for k in range(Lc)) / Lc
        U, sv, _ = np.linalg.svd(Pc)
        Bc = U[:, sv > 0.5]
        ev = np.sort(np.linalg.eigvalsh(Bc.T @ Hc @ Bc))
        # Heisenberg check: H = 4 sum (1 - P) has eigenvalues 8 x (XXX magnon energies); compare with
        # direct diagonalisation of sum (1 - P) on the same cyclic space
        H0 = np.zeros((dim, dim))
        for site in range(Lc):
            nxt = (site + 1) % Lc
            for st in range(dim):
                bits = [(st >> (Lc - 1 - k)) & 1 for k in range(Lc)]
                nb = bits.copy(); nb[site], nb[nxt] = bits[nxt], bits[site]
                st2 = sum(b << (Lc - 1 - k) for k, b in enumerate(nb))
                H0[st, st] += 1
                H0[st2, st] -= 1
        ev0 = np.sort(np.linalg.eigvalsh(Bc.T @ (4 * H0) @ Bc))
        spec[str(Lc)] = {"n_cyclic": int(Bc.shape[1]), "max_dev_from_4*Heisenberg": float(np.abs(ev - ev0).max()),
                         "spectrum": [round(float(e), 6) for e in ev]}
    rep["cyclic su(2) spectra (units g^2N/16pi^2)"] = spec
    return rep


if __name__ == "__main__":
    rep = run()
    print(json.dumps({k: v for k, v in rep.items() if k != "cyclic su(2) spectra (units g^2N/16pi^2)"}, indent=1))
    print({k: (v["n_cyclic"], v["max_dev_from_4*Heisenberg"]) for k, v in rep["cyclic su(2) spectra (units g^2N/16pi^2)"].items()})
    json.dump(rep, open("out/su2_density.json", "w"), indent=1)
