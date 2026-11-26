"""gates for w2s4_wt and w2s4_psi.canon_rows_poly:
 (1) canon_rows_poly == canon_rows on the (K_b, xi) family (degree <= 2; components 15..34 zero);
 (2) the spin action on Sigma^* used for eta (qa_s1.spin second component) equals the contragredient -H_l^T;
 (3) eta_w: a joint weight vector of T_R in S_+ (x) W^* (generic S_+ part, Gaussian-integer entries);
 (4) equivariance: restricted Q-columns of the (K_b, eta) family and the tree functional S(eta_w) acquire exp(i t (mu1+mu2)) resp.
     exp(-i t lambda_eta) when every leg polarisation is rotated by exp(t H_k) (t = 0.7, k = 0, 1, 2);
 (5) dimensions of the restricted psi spaces."""
import json, os
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2s4_psi as PS, w2s4_wt as WT, w2s4_KX as KX, w2eng as WE, w2_run_eng1 as R1
OUT = os.path.join(H.OUTD, 'w2')
out = {}
qp = KX.cached('qpoly', D.qpoly)
R = WE.Rng(21)
# (1)
labs = PS.labels(KX.FAM)
dmax = 0.0; zmax = 0.0
for (t1, t2) in [('AV', 'lamsP'), ('lamM', 'AsW'), ('cbs', 'lamsP'), ('cb', 'lamM')]:
    u1, u2 = R.pol(t1), R.pol(t2); p = R1.MOMS[3]
    a = PS.canon_rows(qp, KX.FAM, labs, t1, u1, t2, u2, p)
    b = PS.canon_rows_poly(qp, KX.FAM, labs, t1, u1, t2, u2, p)
    dmax = max(dmax, float(np.abs(a - b[:, :15]).max())); zmax = max(zmax, float(np.abs(b[:, 15:]).max()))
out['(1) poly rows == stencil rows (degree <= 2): max |diff|'] = dmax
out['(1) components 15..34 for degree <= 2: max'] = zmax
# (2)
out['(2) max |Sgs + H_l^T| over the three generators'] = max(float(np.abs(g['Sgs'] + g['l'].T).max()) for g in WT.GENS)
# (3) eta_w in S_+ (x) W^*
B = np.column_stack([np.asarray(v, dtype=complex) for v in H.E.BASIS['lamsP']])
Hs = [g['ls'] for g in WT.GENS]
comb = sum(c * h for c, h in zip((1.0, np.sqrt(2.0), np.sqrt(3.0)), Hs))
Mr = np.linalg.pinv(B) @ comb @ B
w, V = np.linalg.eig(Mr)
groups = {}
for i in range(len(w)):
    groups.setdefault((round(w[i].real, 6), round(w[i].imag, 6)), []).append(V[:, i])
out['(3) T_R eigenspaces in lamsP (dimensions)'] = sorted(len(v) for v in groups.values())
key = sorted(groups)[0]
E2 = B @ np.column_stack(groups[key])                       # 2-dim eigenspace S_+ (x) w
import sympy as sp
P = E2 @ np.linalg.pinv(E2)
Ps = sp.Matrix(16, 16, lambda i, j: sp.nsimplify(round(P[i, j].real, 9)) + sp.I * sp.nsimplify(round(P[i, j].imag, 9)))
Rr, piv = Ps.T.rref()
vs = [np.array([complex(sp.N(x)) for x in Rr.row(r)]) for r in range(len(piv))]
eta = 2 * vs[0] + 1 * vs[1] if len(vs) > 1 else vs[0]
den = 1
for z in eta:
    for x in (z.real, z.imag):
        from fractions import Fraction
        den = np.lcm(den, Fraction(x).limit_denominator(64).denominator)
eta = np.round(eta * den, 9)
lam_eta = WT.eta_weight(eta)
out['(3) eta_w'] = [str(complex(z)) for z in eta]
out['(3) lambda_eta'] = lam_eta.tolist()
# (5) restricted dimensions
FAMKE = [(2, 'cb', 'ls', None), (3, 'As', 'ls', None), (3, 'l', 'cs', None), (3, 'cb', 'ls', 1)]
labsKE = PS.labels(FAMKE)
T, desc = WT.restriction(FAMKE, labsKE, -lam_eta)
out['(5) (K_b, eta) family: generic / restricted'] = [len(labsKE), T.shape[1]]
# (4) equivariance of restricted Q-columns and of S(eta_w)
Seta = DF.S_eta(eta)
dq = 0.0; ds = 0.0; vq = 0.0; vs_ = 0.0
tt = 0.7
for (t1, t2) in [('AW', 'lamsP'), ('lamM', 'AsW'), ('cbs', 'lamsM'), ('AV', 'lamsM')]:
    u1, u2 = R.pol(t1), R.pol(t2); p = R1.MOMS[1]
    A0 = PS.canon_rows_poly(qp, FAMKE, labsKE, t1, u1, t2, u2, p).T @ T          # (35, nres)
    S0 = np.array(D.canon_vec(Seta, t1, u1, t2, u2, p))
    for k in range(3):
        v1, v2 = WT.rot(t1, u1, tt, k), WT.rot(t2, u2, tt, k)
        A1 = PS.canon_rows_poly(qp, FAMKE, labsKE, t1, v1, t2, v2, p).T @ T
        ph = np.array([np.exp(1j * tt * (WT.basis(d[1])[1][d[3], k] + WT.basis(d[2])[1][d[4], k])) for d in desc])
        dq = max(dq, float(np.abs(A1 - A0 * ph[None, :]).max())); vq = max(vq, float(np.abs(A0).max()))
        S1v = np.array(D.canon_vec(Seta, t1, v1, t2, v2, p))
        ds = max(ds, float(np.abs(S1v - np.exp(-1j * tt * lam_eta[k]) * S0).max())); vs_ = max(vs_, float(np.abs(S0).max()))
out['(4) restricted psi columns: max |rotated - phase x original| / max'] = [dq, vq]
out['(4) S(eta_w): max |rotated - exp(-i t lambda_eta) x original| / max'] = [ds, vs_]
out['pass'] = (dmax < 1e-8 and zmax < 1e-8 and out['(2) max |Sgs + H_l^T| over the three generators'] < 1e-12
               and dq < 1e-8 and vq > 0 and ds < 1e-8 and vs_ > 0)
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(OUT, 't_w2s4_wt.json'), 'w'), indent=1)
np.save(os.path.join(OUT, 'eta_w.npy'), eta)
