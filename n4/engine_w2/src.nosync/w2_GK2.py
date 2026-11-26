"""Lane W2 session 2, item (a): exactness of the closed directions of F_1^(1)(K_b) (w2_GK.py).
Exact directions: Q psi, psi in the b-linear covariant degree -2 two-leg functionals of functional weight -1 (w2cov.K_psi_cands,
position degree <= 2).  Coordinates: the closed directions z_j and the exact images on the canonical data of the degree -1
sectors; the cohomology = closed / exact; the sector parts S(K_b)_d are tested for exactness as well."""
import os, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2dens as D
import w2dfun as DF
import w2sym as WS
import w2cov as WC
import w2lin2 as WL2
import w2_GK as GK
OUTW = os.path.join(H.OUTD, 'w2')


def run(b=(1, -1, 2, 1), log=print):
    t0 = time.time()
    b = np.asarray(b, dtype=float)
    qp = D.qpoly()
    P = WC.K_psi_cands(b)
    pn = list(P)
    QP = [D.Qd(P[k], qp) for k in pn]
    log('   psi candidates %d (%.0f s)' % (len(pn), time.time() - t0))
    G = GK.closed_functionals(b)
    Gc = [G[j] for j in range(0, len(G), 2)]
    SK = DF.S_K(b)
    secs = [DF.sector(SK, d) for d in ('perp', 'lam', 'VPsi')]
    cf = GK.configs(GK.SEC_M1, 3, 601)
    # rank of exact images
    rows_e = GK.canon_rows(QP, cf)
    Me = np.array([[WL2.WL.to_mod(x) for x in r] for r in rows_e], dtype=np.int64)
    _, pe = WL2.rref_restricted(Me, Me.shape[1], WL2.P1)
    re = len(pe)
    rows_ez = GK.canon_rows(QP + Gc, cf)
    Mz = np.array([[WL2.WL.to_mod(x) for x in r] for r in rows_ez], dtype=np.int64)
    _, pz = WL2.rref_restricted(Mz, Mz.shape[1], WL2.P1)
    rz = len(pz)
    rows_ezs = GK.canon_rows(QP + Gc + secs, cf)
    Ms = np.array([[WL2.WL.to_mod(x) for x in r] for r in rows_ezs], dtype=np.int64)
    _, ps = WL2.rref_restricted(Ms, Ms.shape[1], WL2.P1)
    rs = len(ps)
    rows_es = GK.canon_rows(QP + secs, cf)
    Mes = np.array([[WL2.WL.to_mod(x) for x in r] for r in rows_es], dtype=np.int64)
    _, pes = WL2.rref_restricted(Mes, Mes.shape[1], WL2.P1)
    # per closed direction: exact?
    ex = {}
    for j, g in enumerate(Gc):
        rr = GK.canon_rows(QP + [g], cf)
        Mj = np.array([[WL2.WL.to_mod(x) for x in r] for r in rr], dtype=np.int64)
        _, pj = WL2.rref_restricted(Mj, Mj.shape[1], WL2.P1)
        ex['z%d' % j] = (len(pj) == re)
    out = {'psi candidates': len(pn), 'rank exact (real)': re, 'rank exact + closed (real)': rz,
           'rank exact + closed + sector parts (real)': rs, 'rank exact + sector parts (real)': len(pes),
           'closed (complex)': len(Gc), 'H^{-1} (complex) = closed - exact': (rz - re) // 2,
           'sector parts inside closed span': rs == rz, 'sector parts independent of exact': len(pes) - re == 6,
           'closed direction exact?': ex, 'seconds': round(time.time() - t0, 1)}
    return out


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A_GK2.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
