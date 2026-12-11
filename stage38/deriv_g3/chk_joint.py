#!/usr/bin/env python3
"""Stage 38 / deriv_g3: JOINT c = Phi^dd = 0 exactness test of  Out - Lift  at orders g^2 and g^3 together.

At c = Phi^dd = 0 and saturated J_L, s_0 Z = Q_lin Z + X E  (Q V_{+a} = -2 lbar_a; s_0 lambda^dd_- = -i E, E = nabla_{+a}
lbar^a with its nonlinear part).  Out - Lift is s_0-exact at this level iff there are X1 (one V), X2 (two V) and
V-polynomials Z2, Z3 with
   g^2 (lbar V):    P2 := Out2 - Lift2            = Q Z2 + X1 E_lin
   g^3 (lbar V V):  P3 := Out3 - Lift3 (lift at g^3) = Q Z3 + X1 E_nl + X2 E_lin .
Q-images are tested by the antisymmetrizer A (lbar_0 -> V_0, then leg 0 <-> leg 1 with colour C <-> D; P in im Q iff
A(P) = 0).  Unknowns X1, X2 by joint least squares.  The X1 E_nl parts are produced by ops36 (X1 * d^k E with E =
Elam, so the same coefficients give both orders).  Residual 0 = consistent with the claim at c = 0 (necessary
condition; ghost terms of non-covariant primitives are not checked); residual > 0 = Out - Lift is not s_0-exact even
with non-covariant primitives.  Usage: python3 chk_joint.py <0|A|B> <b> [two|total]  -> out/joint_<pat><b>_<part>.json"""
import itertools, json, sys, time
import numpy as np
import sympy as sp
import lib38 as T, basis38 as BS, ana38 as A, chk_qexact as QX

L, O = T.L, T.O
LG = L.LEGS
FREE2, FREE3 = ["A", "B", "C", "D"], ["A", "B", "C", "D", "E"]


def sample_closed(nfree, n, seed):
    rng = np.random.default_rng(seed)
    s = set()
    while len(s) < n:
        t = tuple(int(x) for x in rng.integers(0, 8, size=nfree))
        s.add(t)
        t2 = list(t); t2[2], t2[3] = t2[3], t2[2]
        s.add(tuple(t2))
    return sorted(s)


S2 = sample_closed(4, 120, 381)
S3 = QX.SAMPLE
SY2 = L.syms_for(T.EXT2) + list(LG[0]["V"])
SY3 = QX.SYMS


def dmono(op, dirs):
    for a in dirs:
        op = O.d(op, "+", a)
    return op


def X1_generators(nder):
    """X1 * d^J E: X1 = d^I V_a (one V), |I| + |J| = nder, colour in COL2 (x = V, y = E)"""
    out = []
    for k in range(nder + 1):
        for I in itertools.combinations_with_replacement((0, 1), k):
            for J in itertools.combinations_with_replacement((0, 1), nder - k):
                for a in (0, 1):
                    for cn, col in O.COL2():
                        out.append((f"X1 d{I}V_{a} d{J}E [{cn}]", O.pair(dmono(O.Vp(a), I), dmono(BS.E(), J), col)))
    return out


def vecs(cds, free, sample, syms):
    return QX.compress(cds, free, sample, syms)


def antisym2(cd):
    """leg 0 (lbar, C) <-> leg 1 (V, D) after lbar_0 -> V_0, for two-leg polynomials"""
    return QX.antisym(cd)


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    part = sys.argv[3] if len(sys.argv) > 3 else "two"
    t0 = time.time()
    g2, g3 = A.files(pat, b)
    tot2, one2, two2 = A.load_total(g2)
    tot3, one3, two3 = A.load_total(g3)
    if pat == "0":
        LIFT, nder2 = BS.lift0(), 1
    else:
        LIFT, nder2 = BS.lift(pat, b), 2
    O2 = two2 if part == "two" else tot2
    O3 = two3 if part == "two" else tot3
    P2 = L.add_cdict(O2, A.me(LIFT, T.EXT2), -1)
    P3 = L.add_cdict(O3, A.me(LIFT, T.EXT3), -1)
    gens1 = X1_generators(nder2 - 0)
    gens2 = QX.E_space(nder2)                         # X2 E_lin at g^3 (X2: two V, nder2 - 1 momenta)
    reading = sys.argv[4] if len(sys.argv) > 4 else "none"
    if reading != "none":                              # Wch analogues as extra g^3 columns (free coefficients)
        if pat == "0":
            gens2 = gens2 + [A.me(BS.wch0(p), T.EXT3) for p in BS.PERMS]
        else:
            lor = BS.wch_lorentz(b)
            ks = {"nat": [0, 3, 6], "all": list(range(9)), "prime": [3, 4, 5, 6, 7, 8]}[reading]
            gens2 = gens2 + [A.me(BS.tri_sum(lor[k][1], BS.chain_col(p)), T.EXT3) for k in ks for p in BS.PERMS]
            if reading == "prime":
                gens2 = gens2 + [A.me(O.add(BS.tri_sum(lor[0][1], BS.chain_col(p)), BS.tri_sum(lor[1][1], BS.chain_col(p))), T.EXT3) for p in BS.PERMS]
    part = part + ("" if reading == "none" else "_W" + reading)
    print("generators X1, X2:", len(gens1), len(gens2), round(time.time() - t0, 1), flush=True)
    # g^2 block
    c2 = [antisym2(A.me(op, T.EXT2)) for _, op in gens1]
    M2 = vecs([antisym2(P2)] + c2, FREE2, S2, SY2)
    # g^3 block
    c3 = [QX.antisym(A.me(op, T.EXT3)) for _, op in gens1] + [QX.antisym(e) for e in gens2]
    M3 = vecs([QX.antisym(P3)] + c3, FREE3, S3, SY3)
    n1, n2 = len(gens1), len(gens2)
    G2 = np.hstack([M2[:, 1:], np.zeros((M2.shape[0], n2), dtype=complex)])
    G3 = M3[:, 1:]
    G = np.vstack([G2, G3])
    y = np.concatenate([M2[:, 0], M3[:, 0]])
    print("system (compressed)", G.shape, round(time.time() - t0, 1), flush=True)
    r, *_ = np.linalg.lstsq(G, y, rcond=None)
    res = y - G @ r
    out = dict(pattern=pat, b=b, part=part, norm_A_P2=float(np.linalg.norm(M2[:, 0])), norm_A_P3=float(np.linalg.norm(M3[:, 0])),
               resid_total=float(np.linalg.norm(res)), resid_g2=float(np.linalg.norm(res[:M2.shape[0]])),
               resid_g3=float(np.linalg.norm(res[M2.shape[0]:])), rank=int(np.linalg.matrix_rank(G, tol=1e-8)))
    # g^3 only, X1 free (decoupled) - for comparison
    r3, *_ = np.linalg.lstsq(M3[:, 1:], M3[:, 0], rcond=None)
    out["resid_g3_decoupled"] = float(np.linalg.norm(M3[:, 0] - M3[:, 1:] @ r3))
    out["seconds"] = round(time.time() - t0, 1)
    print(out, flush=True)
    json.dump(out, open(T.OUT / f"joint_{pat}{b}_{part}.json", "w"), indent=1)
