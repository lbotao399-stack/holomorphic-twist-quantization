"""Ch3-4 (closing discrepancy 4): can a finite counterterm bracket remove the order-g^3 remainder?

R' = (lambdabar-channel order-g^3 output) - (covariant completion of the off-shell order-g^2 output) on the
gauge-invariant eta^{IB} phibar_I fhat_B.  The bracket {dS_fin, eta phibar fhat} of ANY local finite counterterm of
dimension <= 4 and ghost number 0 reaches this channel at zero momentum only through (power counting; fhat = f_++ +
xi lambda^{ddagger -}; f_++ at zero momentum = g[V_+, V_+]):
  (i)   lambda_- lambdabar V terms of dS_fin.  BRST at (c, lambda, lambdabar) forbids any lambda lambdabar dc term
        (the defect [Delta_BRST . Gamma] has none, fincount.py), so these are the gauge completion of a gaugino kinetic
        term M lambda nabla lambdabar:  bracket = phibar eta M (nabla_+^a lambdabar_a)  ->  N_{CX} F_{XED}, N = eta M;
  (iii) V^{ddagger} xi N_Q lambdabar (finite correction of Q V):  bracket = phibar eta g [V_+, N_Q lambdabar]
        ->  sum_B eta_{CB} F_{BEX} N_Q{}_{XD}.
(V^{ddagger} dc and V^{ddagger}[V,c] counterterms are s_0-equivalent to field-only counterterms and change the class by
exact terms.)  R' is fitted with arbitrary complex N, N_Q (and, for information, a phibar-connection pattern
rho(E)_{CX} M_{XD} and the covariant prediction itself).  Real least squares (Re/Im stacked).
Usage: python3 g3eom.py VARIANT  -> out/g3eom_<VARIANT>.json"""
import json, pickle, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import g3analyze as GA
import fincount as FC
variant = sys.argv[1] if len(sys.argv) > 1 else "A"
s2 = pickle.load(open(f"out/g3_{variant}_O1_2.pkl", "rb"))["store"]
s3 = pickle.load(open(f"out/g3_{variant}_O1_3.pkl", "rb"))["store"]


def lsq(cols, r):
    Bm = np.array(cols).T
    A = np.vstack([np.hstack([Bm.real, -Bm.imag]), np.hstack([Bm.imag, Bm.real])])
    b = np.concatenate([r.real, r.imag])
    sol, _, rank, _ = np.linalg.lstsq(A, b, rcond=1e-10)
    return float(np.abs(np.einsum("ij,j->i", A, sol) - b).max()), int(rank), A.shape[1]


out = {}
for rn, R in FC.reps_all().items():
    eta = R.get("eta")
    if eta is None:
        out[rn] = "no invariant eta (R contains no adjoint)"
        continue
    con = lambda acc: {k: np.einsum("ab,abcde->cde", eta, v) for k, v in acc.items()}
    pred = con(GA.covariant_prediction_O1(s2, R))
    act = con(GA.actual_O1(s3, R))
    F, rho = R["F"], R["rho"]
    res = {}
    for k in sorted(set(pred) | set(act)):
        r3 = act.get(k, 0) - pred.get(k, 0)
        nC, nD, nE = np.asarray(act.get(k, pred.get(k))).shape
        r = np.asarray(r3).reshape(-1)
        ci, ciii, cii = [], [], []
        for C0 in range(nC):
            for X in range(8):
                T = np.zeros((nC, nD, nE), complex); T[C0] = F[X].T; ci.append(T.reshape(-1))
        G = np.einsum("cb,bex->cex", eta, F)
        for X in range(8):
            for D in range(nD):
                T = np.zeros((nC, nD, nE), complex); T[:, D, :] = G[:, :, X]; ciii.append(T.reshape(-1))
        for X in range(nC):
            for D in range(nD):
                T = np.zeros((nC, nD, nE), complex); T[:, D, :] = rho[:, :, X].T; cii.append(T.reshape(-1))
        P = np.asarray(pred.get(k)).reshape(-1)
        entry = dict(remainder_max=float(np.abs(r).max()), prediction_max=float(np.abs(P).max()))
        if entry["remainder_max"] > 1e-12:
            for nm, cols in (("(i) gaugino EOM", ci), ("(iii) Q V correction", ciii), ("(i)+(iii)", ci + ciii),
                             ("(i)+(iii)+covariant prediction", ci + ciii + [P]), ("(ii) phibar connection [info]", cii)):
                rs, rk, nc = lsq(cols, r)
                entry[nm] = dict(residual=rs, rank=rk, columns=nc)
        res[str(k)] = entry
    out[rn] = res
    print(rn, json.dumps(res), flush=True)
json.dump(out, open(f"out/g3eom_{variant}.json", "w"), indent=1)
