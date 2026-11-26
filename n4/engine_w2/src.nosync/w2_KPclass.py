"""Lane W2 session 2, item (a): independence of the classes entering the (K_b,P_b') conditions with psi of position degree 2.
Test: the six columns S(Delta)_d (b,b') and S(M_{b^b'})_d (d = perp, lam, VPsi; M_{b^b'} the M-part of [K_b,P_b'] from the tree
fit) are independent modulo Q of the covariant degree -2 functionals bilinear in (b, b') of functional weight 0 and position degree
<= 2 (w2cov.psi_cands), on the canonical data of the degree -1 sectors.  If independent, the conditions of A1_KP2 stand."""
import os, json, time
import numpy as np
import hk2 as H
import w2dens as D
import w2dfun as DF
import w2cov as WC
import w2lin2 as WL2
import w2_GK as GK
import w2_xieta as XE
import w2_run_eng5 as R5
OUTW = os.path.join(H.OUTD, 'w2')


def rank_of(funcs, cf):
    rows = GK.canon_rows(funcs, cf)
    M = np.array([[WL2.WL.to_mod(x) for x in r] for r in rows], dtype=np.int64)
    _, piv = WL2.rref_restricted(M, M.shape[1], WL2.P1)
    return len(piv)


def run(b=R5.BK, bp=R5.BP, log=print):
    t0 = time.time()
    b = np.asarray(b, float); bp = np.asarray(bp, float)
    qp = D.qpoly()
    P = WC.psi_cands({'b': b, 'B': bp}, 0, maxdeg=2)
    QP = [D.Qd(F, qp) for F in P.values()]
    log('   psi candidates %d (%.0f s)' % (len(P), time.time() - t0))
    SD = DF.S_Delta()
    # M part of [K_b, P_b']: rotation with Om = b^b' (tree fit of A1_KP2: M_ij coefficients)
    fit = json.load(open(os.path.join(OUTW, 'A1_KP2.json')))['[K_b, P_bprime] fit']['M']
    SM = D.PF()
    for k, v in fit.items():
        i, j = int(k[1]), int(k[2])
        SM = SM + DF.S_M(XE.antis(4, i, j)).scale(complex(v.strip('()')).real)
    cols = [DF.sector(SD, d).scale(float(np.dot(b, bp))) for d in ('perp', 'lam', 'VPsi')] + [DF.sector(SM, d) for d in ('perp', 'lam', 'VPsi')]
    cf = GK.configs(GK.SEC_M1, 2, 701)
    re_ = rank_of(QP, cf)
    rc = rank_of(cols, cf)
    rec = rank_of(QP + cols, cf)
    out = {'psi candidates': len(P), 'rank exact (real)': re_, 'rank of the six classes (real)': rc,
           'rank exact + classes (real)': rec, 'classes independent modulo exact (psi degree <= 2)': rec - re_ == rc == 12,
           'seconds': round(time.time() - t0, 1)}
    return out


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A_KPclass.json'), 'w'), indent=1)
    print(json.dumps(r, indent=1))
