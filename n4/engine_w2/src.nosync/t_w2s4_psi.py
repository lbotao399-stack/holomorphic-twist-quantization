"""gate for w2s4_psi: (1) degree <= 1 family of (Delta, xi) == w2_dxi.rows_psi; (2) degree-2 labels == w2dens.canon_vec of
w2dens.Qd of the explicit PF of the label (sampled labels, three configurations, every component)."""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2_dxi as DXI, w2s4_psi as PS, w2eng as WE, w2_run_eng1 as R1
OUT = os.path.join(H.OUTD, 'w2')
qp = D.qpoly()
R = WE.Rng(11)
out = {}
FAM1 = [(0, 'cb', 'ls', None), (1, 'As', 'ls', None), (1, 'l', 'cs', None), (1, 'cb', 'ls', 1)]
labs1 = PS.labels(FAM1); labsD = DXI.labels()
assert len(labs1) == len(labsD)
dmax = 0.0
for (t1, t2) in [('AV', 'lamsP'), ('lamM', 'AsV'), ('cb', 'lamP'), ('cbs', 'lamsM')]:
    u1, u2 = R.pol(t1), R.pol(t2); p = R1.MOMS[2]
    a = PS.canon_rows(qp, FAM1, labs1, t1, u1, t2, u2, p)[:, :5]
    b = DXI.rows_psi(qp, labsD, t1, u1, t2, u2, p)
    # label orders: w2_dxi: mono outer per family; same here
    dmax = max(dmax, float(np.abs(a - b).max()))
out['degree <= 1 vs w2_dxi.rows_psi: max |diff|'] = dmax
FAM2 = [(1, 'cb', 'ls', None), (2, 'As', 'ls', None), (2, 'l', 'cs', None), (2, 'cb', 'ls', 1)]
labs2 = PS.labels(FAM2)
out['labels (K,xi) family'] = len(labs2)
pick = list(range(0, len(labs2), 97)) + [len(labs2) - 1]
dmax = 0.0; vmax = 0.0
for (t1, t2) in [('AV', 'lamsP'), ('lamP', 'AsV'), ('cbs', 'lamsP')]:
    u1, u2 = R.pol(t1), R.pol(t2); p = R1.MOMS[4]
    A = PS.canon_rows(qp, FAM2, labs2, t1, u1, t2, u2, p)
    for n in pick:
        mono, s1, s2, i, j, nu = labs2[n]
        Ei = np.zeros((D.DIM[s1], D.DIM[s2]), dtype=complex); Ei[i, j] = 1
        if nu is None:
            blk = lambda k1, k2, Ei=Ei: Ei
        else:
            blk = lambda k1, k2, Ei=Ei, nu=nu: 1j * k1[nu] * Ei
        F = D.PF(); F.add(mono, s1, s2, blk)
        ref = np.array(D.canon_vec(D.Qd(F, qp), t1, u1, t2, u2, p))
        dmax = max(dmax, float(np.abs(A[n] - ref).max())); vmax = max(vmax, float(np.abs(ref).max()))
out['degree 2 vs canon_vec(Qd(PF)): max |diff|'] = dmax
out['max |value|'] = vmax
out['pass'] = out['degree <= 1 vs w2_dxi.rows_psi: max |diff|'] < 1e-9 and dmax < 1e-9 and vmax > 0
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(OUT, 't_w2s4_psi.json'), 'w'), indent=1)
