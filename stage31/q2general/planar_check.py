#!/usr/bin/env python3
"""Stage 31 / q2general, check (a): the general-tensor chain, specialized to gl(N) with one adjoint chiral multiplet
and Wbar = (ybar/3) tr phibar^3, reproduces Stage 24 (qn_closed.json / s2_results.json) on all 16 pairs and 64 words.

Method (finite-N numerics, no planar approximation put in by hand):
  * gl(N), orthonormal Hermitian basis T_A (tr T_A T_B = delta), matrix letters X = X^A T_A (kappa = delta), N = 3..6.
  * The operator is the OPEN matrix product O_ij = (X_0 X_1 ... X_n)_ij of the word.  For each chain order sigma the
    general chain B_n (chain.py, article convention, M = M_EXACT) is contracted with O; the output E^d E'^e (E at the
    point zeta, E' at zeta') is probed with elementary matrices,  E = E_{01}, E' = E_{12}, entry (i, j) = (0, 2):
        alpha  = coefficient of (E E')_ij   (E left)       alpha' = coefficient of (E' E)_ij   (E right)
    which isolates these two structures from tr(E) E', delta_ij tr(E E'), ... exactly for N >= 3.
  * alpha(N) is a polynomial of degree <= n in N (gl(N) colour factors have no 1/N); fitted on N = 3..6 (one more
    point than unknowns at n = 2, so the fit is tested).  The N^n coefficient is the planar density.
  * Stage 24 letters (c, f, phibar, Psi) = (lam_c c, lam_b b, lam_g gamma, lam_be beta) (Hermitian-basis matrices).
    Matching the tree-level S matrices of stage24 fixes lam_c = i (g_24 = g), lam_b = sqrt2 lam_g lam_be / lam_c,
    sqrt2 i ybar_24 = lam_be ybar / lam_g^2; lam_g = 1 is a free choice (Stage 24 (i)).  lam_be and the per-loop
    factor kappa are fitted on the 16 one-loop words; then all 64 two-loop words are a prediction.
Writes planar_check.json
"""
import itertools, json
from pathlib import Path
import numpy as np
import sympy as sp
import theories as TH
import chain as CH

ROOT = Path(__file__).resolve().parents[2]
L = ["c", "b", "g", "be"]


def elem(N, k, l):
    m = np.zeros((N, N), complex); m[k, l] = 1; return m


def probes(T, N):
    pE = np.einsum("dij,ji->d", T, elem(N, 0, 1))      # components of E_{01}:  E^d = tr(T_d E_{01})
    pEp = np.einsum("dij,ji->d", T, elem(N, 1, 2))
    return pE, pEp


def chain_contract(word, S, M, Ocomp, pE, pEp):
    """sum over input indices of O[a_0..a_n] B(word)[a_0..a_n, d, e] probed: returns dict (E,E') -> (alpha, alpha')"""
    out = {}
    first = S[word[0]]
    for (E, U), A in first.items():
        cur = {(E, U): np.einsum("xdu,x...->du...", A, Ocomp)}        # (d, u, a_1, ..., a_n)
        for X in word[1:]:
            nxt = {}
            for (E_, U_), T_ in cur.items():
                V = CH.CONJ[U_]
                mUV = M.get((U_, V), 0)
                for (V2, U2), B in S[X].items():
                    if V2 != V or mUV == 0:
                        continue
                    R = mUV * np.einsum("du x...,xuw->dw...".replace(" ", ""), T_, B)   # contract u and next input
                    nxt[(E_, U2)] = nxt.get((E_, U2), 0) + R
            cur = nxt
        for (E_, Ep), R in cur.items():                                  # R: (d, e)
            out[(E_, Ep)] = out.get((E_, Ep), 0) + R
    res = {}
    for key, R in out.items():
        res[key] = (complex(np.einsum("d,de,e->", pE, R, pEp)), complex(np.einsum("d,de,e->", pEp, R, pE)))
    return res


def open_product_components(T, word_len, i=0, j=2):
    """O[a_0, ..., a_n] = (T_{a_0} ... T_{a_n})_{ij}"""
    P = T[:, i, :]                              # (a0, k)
    for r in range(1, word_len):
        P = np.einsum("...k,akl->...al", P, T)
    return P[..., j]


def run(Ns=(3, 4, 5, 6)):
    data = {}
    for N in Ns:
        th = TH.gl_adjoint_trace_theory(N, ybar=1.0)
        T = th["T"]
        pE, pEp = probes(T, N)
        for gv, yv, tag in ((1.0, 0.0, "g"), (1.0, 1.0, "g+y")):
            th2 = dict(th); th2["W"] = th["W"] * yv
            # The letter map and the archived file here predate C111.
            # Keep this test independent of the process-wide Q2_SIGNS.
            S = CH.build_S(th2, gv, convention="preC111")
            for n in (1, 2):
                O = open_product_components(T, n + 1)
                for w in itertools.product(L, repeat=n + 1):
                    r = chain_contract(w, S, CH.M_EXACT, O, pE, pEp)
                    for (E, Ep), (al, alp) in r.items():
                        data.setdefault((n, w, E, Ep, tag), {})[N] = (al, alp)
        print("N =", N, "done", flush=True)
    return data


def fit_poly(vals, deg):
    Ns = sorted(vals)
    A = np.array([[float(N) ** k for k in range(deg + 1)] for N in Ns])
    out = []
    for comp in (0, 1):
        y = np.array([vals[N][comp] for N in Ns])
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        out.append((c, float(np.abs(np.einsum("ij,j->i", A, c) - y).max())))
    return out


def stage24():
    S24 = json.load(open(ROOT / "stage24" / "qn_closed.json"))
    g, ybar = sp.symbols("g ybar")
    loc = {"I": sp.I, "g": g, "ybar": ybar, "sqrt": sp.sqrt}
    Smat = {X: sp.Matrix(sp.sympify(S24["S_X (Q_0 on letters)"][X], locals=loc)) for X in L}
    M = sp.Matrix(sp.sympify(S24["M (one-loop pairing)"], locals=loc))
    return Smat, M, g, ybar


def benchmark_basis_test(planar, Smat, M24, g, ybar):
    """ex:benchmark-fan-chain (ch08): letters (c, f := (i/2) fhat, phibar, psihat_+), all written as matrices in ONE basis
    T'_A = zeta T_A (zeta = 1: orthonormal Hermitian, tr T_A T_B = delta; zeta = i: anti-Hermitian), Wbar = (ybar/3) tr phibar^3
    in that basis, S_X computed from Q_0 in these letters, M_{c f} = -i, M_{phibar psihat} = -i/sqrt2, prefactor (N/16pi^2)^n.
    Relative to the Hermitian twisted matrices: c = zeta c_H, f = 2 i zeta b_H, phibar = zeta gamma_H, psihat = i sqrt2 zeta beta_H,
    ybar_H = zeta^3 ybar.  The planar S^pl in Hermitian twisted letters is read off Stage 24 through the exact branch
    lam_A = (i, 2, 1, i sqrt2) (g_24 = g, ybar_24 = ybar_H).  Test: (S_B M S_B ... S_B)_{EE'} = 2^{-n} Lambda_B a_n."""
    lamA = {"c": 1j, "b": 2.0, "g": 1.0, "be": 1j * np.sqrt(2)}
    res = {}
    for zname, zeta in (("zeta=1 (Hermitian)", 1.0), ("zeta=i (anti-Hermitian)", 1j)):
        lamB = {"c": zeta, "b": 2j * zeta, "g": zeta, "be": 1j * np.sqrt(2) * zeta}
        yH = zeta ** 3
        SB = {}
        for X in L:
            Mx = np.array(Smat[X].subs({g: 1, ybar: yH}).evalf(), dtype=complex)
            for i, E in enumerate(L):
                for j, U in enumerate(L):
                    Mx[i, j] *= lamB[X] * lamA[E] * lamA[U] / (lamB[E] * lamB[U] * lamA[X])
            SB[X] = Mx
        MB = np.array(M24.evalf(), dtype=complex)
        dev = {1: 0.0, 2: 0.0}
        devflip = {1: 0.0, 2: 0.0}
        for n in (1, 2):
            for w in itertools.product(L, repeat=n + 1):
                P = SB[w[0]]
                for X in w[1:]:
                    P = P @ MB @ SB[X]
                for E, Ep in itertools.product(L, repeat=2):
                    ag = planar.get((n, w, E, Ep, "g"), (0, 0))[0]
                    agy = planar.get((n, w, E, Ep, "g+y"), (0, 0))[0]
                    a = ag + yH * (agy - ag)
                    Lam = np.prod([lamB[x] for x in w]) / (lamB[E] * lamB[Ep])
                    ref = 0.5 ** n * Lam * a
                    got = P[L.index(E), L.index(Ep)]
                    dev[n] = max(dev[n], abs(got - ref))
                    devflip[n] = max(devflip[n], abs(got - (-1) ** n * ref))
        res[zname] = {"max dev n=1": dev[1], "max dev n=2": dev[2],
                      "max dev with an extra (-1)^n": {"n=1": devflip[1], "n=2": devflip[2]}}
    return res


def main():
    data = run()
    Smat, M24, g, ybar = stage24()

    def bhat(w):
        P = Smat[w[0]]
        for X in w[1:]:
            P = P * M24 * Smat[X]
        return P.applyfunc(sp.expand)

    # planar coefficients a_n[(n, w, E, Ep)] = {'g': N^n coefficient of alpha, ...}; subleading recorded
    planar, fitinfo = {}, {}
    for (n, w, E, Ep, tag), vals in data.items():
        (c, r), (cp, rp) = fit_poly(vals, n)
        planar[(n, w, E, Ep, tag)] = (c[n], cp[n])
        fitinfo[(n, w, E, Ep, tag)] = dict(fit_resid=max(r, rp), subleading=[complex(x) for x in list(c[:n]) + list(cp[:n])])
    # letter map: Stage24 letter = lam * (Hermitian-basis matrix letter of the article convention), lam_g = 1 fixed;
    # tree-level S_24 is reproduced iff g_24 = i g / lam_c, lam_b = sqrt2 lam_g lam_be / lam_c,
    # ybar_24 = lam_be ybar / (sqrt2 i lam_g^2).  We enumerate lam_c, lam_be and the per-loop factor kappa and keep
    # every identification that reproduces ALL one-loop entries exactly; each is then tested at two loops.
    lam_g, gnum, ynum = 1.0, 1.0, 1.0

    def lams(lam_c, lam_be):
        return {"c": lam_c, "g": lam_g, "be": lam_be, "b": np.sqrt(2) * lam_g * lam_be / lam_c}

    def predicted(n, w, E, Ep, lam_c, lam_be, kappa, a):
        lam = lams(lam_c, lam_be)
        return kappa ** n * np.prod([lam[x] for x in w]) / (lam[E] * lam[Ep]) * a

    def stage24_value(n, w, E, Ep, part, lam_c, lam_be):
        g24 = 1j * gnum / lam_c
        y24 = lam_be * ynum / (np.sqrt(2) * 1j * lam_g ** 2)
        B = bhat(w)[L.index(E), L.index(Ep)]
        return complex(B.subs({g: g24, ybar: (y24 if part == "g+y" else 0)}))

    def dev_n(n, lam_c, lam_be, kappa, rows=None):
        dev, nz = 0.0, set()
        for w in itertools.product(L, repeat=n + 1):
            for E, Ep in itertools.product(L, repeat=2):
                for tag in ("g", "g+y"):
                    a = planar.get((n, w, E, Ep, tag), (0, 0))[0]
                    pred = predicted(n, w, E, Ep, lam_c, lam_be, kappa, a)
                    ref = stage24_value(n, w, E, Ep, tag, lam_c, lam_be)
                    dev = max(dev, abs(pred - ref))
                    if abs(ref) > 1e-12 or abs(pred) > 1e-12:
                        nz.add(w)
                        if rows is not None:
                            rows.setdefault(" ".join(w), {})[f"{E} {Ep} [{tag}]"] = [
                                round(pred.real, 12), round(pred.imag, 12), round(ref.real, 12), round(ref.imag, 12)]
        return dev, nz

    fits = []
    for lam_c in (1j, -1j):
        for lam_be in (1j * np.sqrt(2), -1j * np.sqrt(2), np.sqrt(2), -np.sqrt(2), 1, -1, 1j, -1j):
            for kappa in (0.25, -0.25, 0.5, -0.5, 1, -1, 2, -2, 4, -4, 0.5j, -0.5j, 1j, -1j):
                d1, _ = dev_n(1, lam_c, lam_be, kappa)
                if d1 < 1e-9:
                    d2, nz2 = dev_n(2, lam_c, lam_be, kappa)
                    fits.append(dict(lam_c=str(lam_c), lam_beta=str(lam_be), kappa=str(kappa), g_24=str(1j / lam_c) + " g",
                                     lam_b=str(lams(lam_c, lam_be)["b"]), ybar_24=str(lam_be / (np.sqrt(2) * 1j)) + " ybar",
                                     one_loop_dev=d1, two_loop_dev=d2, two_loop_nonzero_words=len(nz2)))
    for f in fits:
        print("exact identification:", f)
    bench = benchmark_basis_test(planar, Smat, M24, g, ybar)
    for k, v in bench.items():
        print("ch08 benchmark basis", k, v)
    lam_c, lam_be, kappa = 1j, 1j * np.sqrt(2), 0.5            # the branch Psi_24 = +psihat, f_24 = +fhat/2
    rows = {}
    dev1, _ = dev_n(1, lam_c, lam_be, kappa)
    dev2, nz = dev_n(2, lam_c, lam_be, kappa, rows)
    # reversed placement alpha' (E on the right) at leading order must vanish for the chain order of the word
    maxrev = max(abs(v[1]) for k, v in planar.items())
    maxfit = max(v["fit_resid"] for v in fitinfo.values())
    assert len(fits) == 8 and len(nz) == 20, (fits, len(nz))
    assert all(f["two_loop_nonzero_words"] == 20 and f["two_loop_dev"] < 1e-9 for f in fits)
    assert all(np.isfinite(v) and v < 1e-9 for v in (dev1, dev2, maxrev, maxfit))
    print("two-loop prediction vs Stage 24: max dev", dev2, "| nonzero words", len(nz))
    print("planar coefficient of (E' E) with E at zeta (must be 0):", maxrev, "| polynomial fit residual:", maxfit)
    out = {"Ns": [3, 4, 5, 6], "letter map (Stage24 = lam * twisted, Hermitian-basis matrices)":
           {"lam_c": "i", "lam_gamma": 1, "lam_beta": str(lam_be), "lam_b": "sqrt2 lam_gamma lam_beta / lam_c",
            "g_24": "g", "ybar_24": "lam_beta ybar / (sqrt2 i lam_gamma^2)"},
           "per-loop factor kappa: Bhat_24 = kappa^n (lam...) a_n, a_n = N^n coefficient": str(kappa),
           "all exact identifications (lam_g = 1)": fits,
           "ch08 benchmark basis (c, f := (i/2) fhat, phibar, psihat) in a uniform matrix basis X = X^A T'_A, T' = zeta T": bench,
           "one-loop max deviation (16 words x 16 outputs x 2 coupling parts)": dev1,
           "two-loop max deviation (64 words x 16 outputs x 2 coupling parts)": dev2,
           "two-loop nonzero words": len(nz),
           "max planar coefficient of the reversed structure (E' E)": maxrev,
           "max polynomial-fit residual (N = 3..6)": maxfit,
           "two-loop rows [pred re, im, stage24 re, im]": rows}
    json.dump(out, open("planar_check.json", "w"), indent=1)


if __name__ == "__main__":
    main()
