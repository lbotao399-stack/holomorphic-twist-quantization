"""Lane W2 session 3, item (b), tree level of (eta, eta'): classical master equation along (eta1, eta2) in frame Psi with the
EXACT two-injection bracket (w2br2; replaces the incomplete w2dens2.brd_x of session 2):
    X := {S(eta1), S(eta2)} - Q S^(2)_Psi(eps1, eps2)  =  S([eta1, eta2])
S(eta) = s0(eta) + sum_mu x^mu S_2(rho(e_mu) eta);  S^(2)_Psi(eps1, eps2) = sum_{mu,nu} x^mu x^nu S^(2)_Psi(rho_mu eta1, rho_nu eta2)
(w2eng.s2_terms incl. the cbar cbar term);  fit of X onto S(K_{e_r}), S(Delta), S(P_{e_r}), S(M_ij), S(R_ij) (canonical data up to
position degree two, all sectors).  NEG: without the cbar cbar term of S^(2)_Psi.
usage: python3 w2s3_ee_cme.py PM|PP"""
import os, sys, json, time
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2br2 as B2, w2_xieta as XE
import w2_run_eng1 as R1, w2_run_eng2 as R2_
SA, SO = H.SA, H.SO
SS = [np.asarray(m) for m in H.S1.SS]
OUTW = os.path.join(H.OUTD, 'w2')


def S2eps(eta1, eta2, cbcb=True):
    F = D.PF()
    for mu in range(4):
        for nu in range(4):
            F = DF.from_terms(DF.WE.s2_terms(SS[mu] @ np.asarray(eta1), SS[nu] @ np.asarray(eta2), cbcb), mono=(mu, nu), F=F)
    return F


def run(eta1, eta2, log=print, ncfg=3, seed=4):
    t0 = time.time()
    S1e = DF.S_eta(np.asarray(eta1)); S2e = DF.S_eta(np.asarray(eta2))
    syms = {m: B2.Sym2(S1e.d[m], 0) for m in S1e.d if S1e.d[m]}
    log('   Sym2 of S(eta1) monomials %.0f s' % (time.time() - t0))
    qp = D.qpoly()
    QS2 = D.Qd(S2eps(eta1, eta2), qp)
    QS2n = D.Qd(S2eps(eta1, eta2, cbcb=False), qp)
    gens = {'Delta': DF.S_Delta()}
    for r in range(4):
        gens['K%d' % r] = DF.S_K(np.eye(4)[r]); gens['P%d' % r] = DF.S_P(np.eye(4)[r])
    for (i, j) in XE.OMB:
        gens['M%d%d' % (i, j)] = DF.S_M(XE.antis(4, i, j))
    for (i, j) in XE.RBS:
        gens['R%d%d' % (i, j)] = DF.S_R(XE.antis(6, i, j))
    names = list(gens)
    R = np.random.default_rng(seed)
    def rpol(t):
        B = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
    rows, rhs, rhsn = [], [], []
    for (t1, t2) in R1.BOS:
        for k in range(ncfg):
            u1, u2 = rpol(t1), rpol(t2); p = R1.MOMS[int(R.integers(0, 6))]
            br = B2.canon_bracket_pf(lambda m: syms[m], S1e, S2e, t1, u1, t2, u2, p)
            q = np.array(D.canon_vec(QS2, t1, u1, t2, u2, p)); qn = np.array(D.canon_vec(QS2n, t1, u1, t2, u2, p))
            gv = [np.array(D.canon_vec(gens[nm], t1, u1, t2, u2, p)) for nm in names]
            for c in range(15):
                rows.append([g[c] for g in gv]); rhs.append(br[c] - q[c]); rhsn.append(br[c] - qn[c])
        log('   sector %s,%s (%.0f s)' % (t1, t2, time.time() - t0))
    A = np.array(rows); b = np.array(rhs); bn = np.array(rhsn)
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    xn, *_ = np.linalg.lstsq(A, bn, rcond=None)
    res = float(np.abs(A @ x - b).max()); resn = float(np.abs(A @ xn - bn).max())
    coef = {nm: complex(np.round(x[k].real, 8), np.round(x[k].imag, 8)) for k, nm in enumerate(names) if abs(x[k]) > 1e-8}
    return {'fit coefficients (nonzero)': {k: str(v) for k, v in coef.items()}, 'residual': res, 'scale': float(np.abs(b).max()),
            'NEG (no cbar cbar term) residual': resn, 'rows': len(rows), 'seconds': round(time.time() - t0, 1)}


if __name__ == '__main__':
    which = sys.argv[1]
    eta1 = R2_.ETA['P1']
    eta2 = R2_.ETA['M1'] if which == 'PM' else SO.eta_generic('P', coef=(2, 1, 0, -1, 1, -2, 1, 1))
    r = run(eta1, eta2)
    print(json.dumps(r, indent=1))
    json.dump(r, open(os.path.join(OUTW, 'S3_ee_cme_%s.json' % which), 'w'), indent=1)
