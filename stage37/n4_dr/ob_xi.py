"""Control: the one-loop obstruction along xi in dimensional reduction, Ob^(1)(xi) = -LIM d/dD R(D), on the
elementary two-point sector (lambda, A): bubbles with one Fierz vertex F(xi0) and one Yukawa/gauge vertex.

Two topologies: (A) closed fermion loop through the bilinear (lambda sigb^M lambda) of F, external
(xi0 sigb_M lambda) and A_M'; (B) open chain lambda sigb^M [loop] sigb_M xi0, external lambda and A_M'.
The residue is quadratic in the external momentum p: R(D) = R_0 + (D-dependent part) with
    d/dD R = -(p^2/6) * d/dD [ sum_{mu in QDS} Gamma^mu X Gamma_mu ]   (from F_0 = N(c) - m Lap(N)/4, m = a(1-a) p^2).
The Wick engine gives the D = 4 residue per topology (automatic signs), which fixes the relative weights c_A, c_B
(Fierz: R(4) = 0 requires c_B = 2 c_A); the D-derivatives are then
    (A): d/dD tr(Gamma^M Gamma^mu Gamma^M' Gamma_mu) = -tr(Gamma^M Gamma^M') (hat/eps parts of M: odd open chain, 0);
    (B): d/dD [lambda Gamma^M Gamma^mu Gamma^M' Gamma_mu Gamma_M xi] = -lambda Gamma^M Gamma^M' Gamma_M xi = 8 lambda Gamma^M' xi,
         the hat-hat cross pairings cancelling (+n_h - n_h), checked by formal.evaluate.
"""
import json
import numpy as np
from cliff10 import SIG, SIGB, w1_pair
from formal import GAM, up, bar, evaluate
import engine as E

np.seterr(all="ignore")


def run():
    f, N = E.su2()
    nadj = 3
    xi0, _, _, _ = w1_pair(+1)
    p = np.array([0.4, -0.3, 0.7, 0.2])
    p2 = p @ p
    emf = lambda ext: {ext[0]: p, ext[1]: -p}
    terms = [E.Fierz_vertex(f, xi0, sign=+1.0), E.V_LLA(f)]

    def topo(ext, m):
        # (A): the xi-slot of F (slot 2) is external -> closed loop through the bilinear
        fext = [e for e in ext if e[0] == 0][0]
        return "A" if fext[1] == 2 else "B"
    out = {}
    for T in "AB":
        res = E.residue_ext(terms, ["L", "A"], emf, filt=lambda e, m, T=T: topo(e, m) == T, nroot=12)
        tot = sum(res.values())
        # tensor (c1, alpha, c2, M) or (c1, M, c2, alpha) depending on order; bring to (alpha, M) colour singlet
        k = list(res.keys())[0]
        kinds = [terms[s[0]].kinds[s[1]] for s in k]
        if kinds == ["A", "L"]:
            tot = np.transpose(tot, (2, 3, 0, 1))
        X = np.einsum("cxcM->xM", tot) / nadj / N
        out[T] = X / p2
    # reference structure (xi0 sigb_M lambda) A_M
    ref = np.stack([xi0 @ SIGB[M] for M in range(10)], axis=1)  # (alpha, M)
    def proj(X):
        c = np.vdot(ref.ravel(), X.ravel()) / np.vdot(ref.ravel(), ref.ravel())
        return complex(c), float(np.abs(X - c * ref).max())
    cA, rA = proj(out["A"])
    cB, rB = proj(out["B"])
    rep = {"D=4 residue / p^2 on (xi0 sigb_M lambda) A_M, topology A": [cA.real, cA.imag, rA],
           "topology B": [cB.real, cB.imag, rB],
           "R(4) total on the projection (Fierz, must vanish)": abs(cA + cB),
           "R(4) total, full (alpha, M') tensor max (must vanish)": float(np.abs(out["A"] + out["B"]).max())}
    # explicit D=4 structures: A ~ c_A * sum_mu tr(G^M G^mu G^M' G_mu) ;  B ~ c_B * chain
    # weights per M' type from the sandwich: tr: spacetime -2*16, internal -4*16 ; chain: (-2)(-8), (-4)(-8)
    # d/dD per M': A: -16 ; B: +8 (both independent of the M' type)
    # the D = 4 values per M' type, for the ratio: spacetime vs internal must match the sandwich weights
    sp_idx, in_idx = [0, 1, 2, 3], [4, 5, 6, 7, 8, 9]
    def proj_sub(X, idx):
        R = ref[:, idx]
        c = np.vdot(R.ravel(), X[:, idx].ravel()) / np.vdot(R.ravel(), R.ravel())
        return complex(c)
    wA = {"spacetime": proj_sub(out["A"], sp_idx), "internal": proj_sub(out["A"], in_idx)}
    wB = {"spacetime": proj_sub(out["B"], sp_idx), "internal": proj_sub(out["B"], in_idx)}
    rep["topology A per M' type"] = {k: v.real for k, v in wA.items()}
    rep["topology B per M' type"] = {k: v.real for k, v in wB.items()}
    # unit weights c_A, c_B from the D = 4 values: A = c_A * (-32 sp | -64 int), B = c_B * (16 sp | 32 int)
    c_A = wA["spacetime"] / (-32)
    c_B = wB["spacetime"] / 16
    rep["c_A, c_B (from spacetime), ratio c_B/c_A"] = [c_A.real, c_B.real, (c_B / c_A).real]
    rep["consistency: internal / spacetime (A: 2, B: 2)"] = [(wA["internal"] / wA["spacetime"]).real, (wB["internal"] / wB["spacetime"]).real]
    # formal check of the hat-hat cancellation in (B)
    X0 = up(xi0)
    lam = np.random.default_rng(2).normal(size=16)
    chains = [[("G", "M"), ("L", "mu"), ("P", GAM[5]), ("L", "mu"), ("G", "M")]]
    r = evaluate(chains, [bar(up(lam))], [X0])
    rep["(B) d/dD by formal.evaluate / (lambda G^5 xi0)  [expected 8]"] = complex(r["dD"] / (bar(up(lam)) @ GAM[5] @ X0)).real
    chainsA = [[("G", "M")], [("P", GAM[5]), ("L", "mu"), ("P", GAM[5]), ("L", "mu")]]
    # (A) trace: evaluate the closed loop as an open matrix and trace over S^+ with the M-chain
    # the M-pair connects the trace and the xi-chain; d/dD = -tr(G^M G^5) (xi G_M lambda)
    dDA = -sum(np.trace((GAM[M] @ GAM[5])[:16, :16]) * (bar(up(lam)) @ GAM[M] @ X0) for M in range(10))
    rep["(A) d/dD / (lambda G^5 xi0)  [expected -16]"] = complex(dDA / (bar(up(lam)) @ GAM[5] @ X0)).real
    rep["Ob(xi) ~ -(p^2/6)(c_A * (-16) + c_B * 8) / c_A"] = (-(1 / 6) * (-16 + 8 * (c_B / c_A))).real
    return rep


if __name__ == "__main__":
    rep = run()
    print(json.dumps(rep, indent=1))
    json.dump(rep, open("out/ob_xi.json", "w"), indent=1)
