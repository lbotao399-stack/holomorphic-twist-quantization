"""Ch3-4: one-loop gaugino equation of motion inserted through the antifield of fhat (coordinator's request).

fhat_B = f_++ + KS lambda^{ddagger}_{L-, B} (engine normalization; C135: 2i lambda^{ddagger -}).  Contracting the antifield
with the one-loop effective action gives the one-site term  phibar_C eta^{CB} KS dGamma_1/dlambda_-^B  with outputs
(lambdabar, V_+) at order g^3:  the matter-loop lambda lambdabar V function (all blocks, fincount.py 'G3', finite part
-2 R_1) with the lambda_- leg amputated.  (Delta_BRST does not contain lambda, so it does not enter dGamma/dlambda at this
order; its insertion fixes the counterterm, fincount.py.)
Totals compared with the covariant completion of the off-shell order-g^2 output:
  (I)  ring graphs + counterterm bracket
  (II) ring graphs + counterterm bracket + antifield-EOM term (all matter blocks)
  (III) ring graphs + counterterm bracket + antifield-EOM term of the blocks that the ring through phibar cannot enter
        (block bases: the complex blocks; = (II) minus the adjoint-block term)
For each, the remainder is decomposed into the invariant gaugino-EOM structure eta_{CX}F_{XED} (zero on the BPS shell
modulo matter terms) and what is left.  Usage: python3 g3antifield.py VARIANT -> out/g3antifield_<VARIANT>.json"""
import json, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import g3fin as GF
import fincount as FC
import g3analyze as GA

R_all = FC.reps_all()


def gamma3(R):
    return -2 * FC.amp(GF.raw["G3"], R, ["C", "D", "E"], 3, 3, 1, "const")      # [B, D, E, i, j, mu]


def restrict(R, sl):
    """the same algebra with the matter representation restricted to the index range sl (one block)"""
    rho = np.zeros_like(R["rho"]); rho[:, sl, sl] = R["rho"][:, sl, sl]
    return dict(R, rho=rho)


def fit_eom(r, eta, F):
    cols = [np.einsum("cx,xed->cde", eta, F)]
    out = {}
    tot = 0.0
    for k, v in r.items():
        A = np.array([c.ravel() for c in cols]).T
        sol, *_ = np.linalg.lstsq(A, v.ravel(), rcond=None)
        tot = max(tot, float(np.abs(A @ sol - v.ravel()).max()))
        out[str(k)] = [complex(sol[0]).real, complex(sol[0]).imag]
    return tot, out


res = {}
for rn, R in R_all.items():
    eta = R.get("eta")
    if eta is None:
        continue
    con = lambda acc: {k: np.einsum("ab,abcde->cde", eta, v) for k, v in acc.items()}
    pred = con(GA.covariant_prediction_O1(GF.s2, R))
    act = con(GA.actual_O1(GF.s3, R))
    br = GF.bracket(-1j * GF.defect(R)[..., 0, :], eta)
    Tall = GF.bracket(gamma3(R), eta)
    blocks = None
    if rn in ("su3_8+3", "su3_8+3+3b"):
        n = R["rho"].shape[1]
        Tadj = GF.bracket(gamma3(restrict(R, slice(0, 8))), eta)
        Tcx = {k: Tall[k] - Tadj[k] for k in Tall}
        blocks = Tcx
    r = {}
    for name, extra in (("(I) graphs + bracket", {}), ("(II) + antifield EOM, all blocks", Tall),
                        ("(III) + antifield EOM, complex blocks", blocks)):
        if extra is None:
            continue
        tot = {k: act.get(k, 0) + br.get(k, 0) + extra.get(k, 0) - pred.get(k, 0) for k in pred}
        resid_eom, coef = fit_eom(tot, eta, R["F"])
        r[name] = dict(difference_max=max(float(np.abs(v).max()) for v in tot.values()),
                       residual_after_removing_invariant_EOM=resid_eom, EOM_coefficient=coef)
    res[rn] = r
    print(rn, json.dumps({k: (v["difference_max"], v["residual_after_removing_invariant_EOM"]) for k, v in r.items()}),
          flush=True)
json.dump(res, open(f"out/g3antifield_{sys.argv[1] if len(sys.argv) > 1 else 'A'}.json", "w"), indent=1)


def span_test():
    """remainders of (I) and (II) in the mixed bases and in 8+3 block against the derivation patterns
    (i) phibar N [V_+, lambdabar] (gaugino EOM with arbitrary N) and (iii) phibar eta g[V_+, N_Q lambdabar] (Q V)"""
    out = {}
    for rn in ("su3_8+3", "su3_(8+3)_mixed_basis", "su3_(8+3+3b)_mixed_basis", "su3_adj_complex_basis"):
        R = R_all[rn]; eta = R["eta"]; F = R["F"]
        con = lambda acc: {k: np.einsum("ab,abcde->cde", eta, v) for k, v in acc.items()}
        pred = con(GA.covariant_prediction_O1(GF.s2, R)); act = con(GA.actual_O1(GF.s3, R))
        br = GF.bracket(-1j * GF.defect(R)[..., 0, :], eta); Tall = GF.bracket(gamma3(R), eta)
        k = ((0, 1), 0)
        nC, nD, nE = pred[k].shape
        ci, ciii = [], []
        for C0 in range(nC):
            for X in range(8):
                T = np.zeros((nC, nD, nE), complex); T[C0] = F[X].T; ci.append(T.ravel())
        G = np.einsum("cb,bex->cex", eta, F)
        for X in range(8):
            for D in range(nD):
                T = np.zeros((nC, nD, nE), complex); T[:, D, :] = G[:, :, X]; ciii.append(T.ravel())
        Bm = np.array(ci + ciii).T
        A = np.vstack([np.hstack([Bm.real, -Bm.imag]), np.hstack([Bm.imag, Bm.real])])
        r = {}
        for nm, v in (("(I)", act[k] + br[k] - pred[k]), ("(II)", act[k] + br[k] + Tall[k] - pred[k])):
            y = np.concatenate([v.ravel().real, v.ravel().imag])
            sol, *_ = np.linalg.lstsq(A, y, rcond=1e-10)
            r[nm] = dict(remainder=float(np.abs(y).max()), after_derivation_patterns=float(np.abs(A @ sol - y).max()))
        out[rn] = r
        print("span", rn, json.dumps(r), flush=True)
    return out


if __name__ == "__main__":
    res["_span_test"] = span_test()
    json.dump(res, open(f"out/g3antifield_{sys.argv[1] if len(sys.argv) > 1 else 'A'}.json", "w"), indent=1)
