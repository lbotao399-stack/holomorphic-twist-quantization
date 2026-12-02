"""Ch3-4: the order-g^3 test on the gauge-invariant eta^{IB} phibar_I fhat_B for a representation whose reference
Majorana pairing delta_{IJ} is NOT the invariant real structure: R = adjoint written in a random unitary basis
(rho' = U rho U^dagger, eta'^{IB} = U_{IB}).  In that basis rho'^T != -rho', so Delta_BRST (B_S part) and every
non-covariant delta_{IJ} contraction of the symbolic networks are switched on.  Compares the summed lambdabar-channel
order-g^3 output with the covariant completion of the off-shell order-g^2 output (both eta'-contracted), per diagram
and in total; also the order-g^3 total restricted to non-covariant networks.  Usage: python3 g3basis.py VARIANT"""
import json, pickle, sys
import numpy as np
import g3analyze as GA
import majcompare as MC
variant = sys.argv[1]
R0 = MC.reps()["su3_adj"]
rng = np.random.default_rng(11)
M = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
U, _ = np.linalg.qr(M)
R = dict(F=R0["F"], rho=np.einsum("ij,ajk,lk->ail", U, R0["rho"], U.conj()),
         Yb=np.einsum("ia,jb,kc,abc->ijk", U, U, U, R0["Yb"]), Y=np.einsum("ia,jb,kc,abc->ijk", U.conj(), U.conj(), U.conj(), R0["Y"]))
real_basis = float(np.abs(R["rho"] + np.transpose(R["rho"], (0, 2, 1))).max())
s2 = pickle.load(open(f"out/g3_{variant}_O1_2.pkl", "rb"))["store"]
s3 = pickle.load(open(f"out/g3_{variant}_O1_3.pkl", "rb"))["store"]
eta = U                                                   # eta'^{IB}
con = lambda acc: {k: np.einsum("ab,abcde->cde", eta, v) for k, v in acc.items()}
pred = con(GA.covariant_prediction_O1(s2, R))
act = con(GA.actual_O1(s3, R))
def ratio(x, y):
    keys = set(x) | set(y)
    z = 0 * next(iter(y.values()))
    num = sum(np.vdot(np.ravel(y.get(k, z)), np.ravel(x.get(k, z))) for k in keys)
    den = sum(np.vdot(np.ravel(v), np.ravel(v)) for v in y.values())
    r = num / den
    return complex(r), max(float(np.abs(x.get(k, 0) - r * y.get(k, 0)).max()) for k in keys), max(float(np.abs(v).max()) for v in y.values())
out = dict(rho_plus_rhoT_max=real_basis)
r, res, sc = ratio(act, pred)
out["g3 total / covariant completion of off-shell g2 (eta'-contracted)"] = [r.real, r.imag, res, sc]
per = {}
for lab in sorted(s3):
    rr, rs, _ = ratio(con(GA.actual_O1(s3, R, {lab})), pred)
    per[lab] = [round(rr.real, 10), round(rr.imag, 10), rs]
out["per diagram (ratio, imag, residual)"] = per
nc = GA.noncov_part(s3, R)
ncv = con(GA.actual_O1(nc, R)) if nc else {}
out["noncovariant-network part of the g3 total, max"] = max([float(np.abs(v).max()) for v in ncv.values()] + [0.0])
out["noncovariant-network part per diagram, max"] = {lab: max([float(np.abs(v).max()) for v in con(GA.actual_O1({lab: nc[lab]}, R)).values()] + [0.0]) for lab in nc}
print(json.dumps({k: v for k, v in out.items() if not k.startswith("per")}, indent=1))
for k, v in per.items():
    print("   ", k, v)
json.dump(out, open(f"out/g3basis_{variant}.json", "w"), indent=1)
