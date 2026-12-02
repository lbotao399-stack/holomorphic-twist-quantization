"""Ch3-4: decomposition of (graphs + counterterm bracket - covariant completion) for representations with complex blocks
into invariant colour structures on (phibar^C, lambdabar^D, V^E):  eta F (C,D,E),  eta d (C,D,E) (symmetric invariant
d_{abc} = tr t_a {t_b, t_c} of the fundamental), and the invariant gaugino-EOM structure eta_{CX} F_{XED}.
Usage: python3 g3fin_decomp.py VARIANT -> out/g3fin_decomp_<VARIANT>.json"""
import json, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import g3fin as GF
import fincount as FC
import g3analyze as GA
import rep as RP
t = RP.su_basis(3)
dsym = np.einsum("aij,bjk,cki->abc", t, t, t) + np.einsum("aij,cjk,bki->abc", t, t, t)
out = {}
for rn, R in FC.reps_all().items():
    eta = R.get("eta")
    if eta is None:
        continue
    con = lambda acc: {k: np.einsum("ab,abcde->cde", eta, v) for k, v in acc.items()}
    pred = con(GA.covariant_prediction_O1(GF.s2, R)); act = con(GA.actual_O1(GF.s3, R))
    br = GF.bracket(-1j * GF.defect(R)[..., 0, :], eta)
    F = R["F"]
    cols = {"eta F": np.einsum("cb,bde->cde", eta, F), "eta d": np.einsum("cb,bde->cde", eta, dsym),
            "EOM eta_CX F_XED": np.einsum("cx,xed->cde", eta, F)}
    res = {}
    for k in sorted(pred):
        r = act[k] + br[k] - pred[k]
        A = np.array([v.ravel() for v in cols.values()]).T
        sol, *_ = np.linalg.lstsq(A, r.ravel(), rcond=None)
        res[str(k)] = dict(difference_max=float(np.abs(r).max()),
                           coefficients={n: [complex(s).real, complex(s).imag] for n, s in zip(cols, sol)},
                           residual=float(np.abs(A @ sol - r.ravel()).max()))
    out[rn] = res
    print(rn, json.dumps(res), flush=True)
json.dump(out, open(f"out/g3fin_decomp_{sys.argv[1] if len(sys.argv) > 1 else 'A'}.json", "w"), indent=1)
