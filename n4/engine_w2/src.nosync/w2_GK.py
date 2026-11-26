"""Lane W2 session 2, item (a): the closed directions of F_1^(1)(K_b) on two legs in frame Psi.
Candidates: w2cov.K_dir_cands(b) (b-linear covariant degree -1 two-leg functionals of functional weight -1, position degree <= 2,
sectors (A_V,A*_V), (A_perp,A*_perp), (lam_ch,lam*_ch), (c,c*), (cbar,cbar*), (cbar,A_V), (cbar*,A*_V)).
Closed space = kernel of Q (frame Psi, Q_Psi leg by leg with the exact polynomial symbols of w2dens) on the canonical data
(alpha, beta^mu, gamma^{rs}) of every degree-0 two-leg sector.  Independent candidates first (rank on canonical data of the
candidates themselves, degree -1 sectors), then the exact null space of their Q-images.  The sector parts S(K_b)_perp,
S(K_b)_lam, S(K_b)_VPsi (with s_K Psi) must lie in the closed space (gate), and the closed space modulo the sector parts is the
G^K_j of the former kb1.py (4 directions in the former gauge fixing) pulled back along j, plus possible cbar directions."""
import os, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2dens as D
import w2dfun as DF
import w2sym as WS
import w2cov as WC
import w2lin2 as WL2
OUTW = os.path.join(H.OUTD, 'w2')
KEYS = ['0', '0b0', '0b1', '0b2', '0b3'] + ['0g%d%d' % (r, s) for r in range(4) for s in range(r, 4)]
SEC_M1 = [('AV', 'AsV'), ('AW', 'AsW'), ('AV', 'AsW'), ('lamP', 'lamsP'), ('lamM', 'lamsM'), ('lamP', 'lamsM'), ('c', 'cs'),
          ('cb', 'cbs'), ('cb', 'AV'), ('cb', 'AW'), ('cbs', 'AsV'), ('cbs', 'AsW')]
SEC_0 = [('c', 'AsV'), ('c', 'AsW'), ('c', 'cb'), ('AV', 'AV'), ('AV', 'AW'), ('AW', 'AW'), ('lamP', 'lamP'), ('lamP', 'lamM'),
         ('lamM', 'lamM'), ('AV', 'cbs'), ('AW', 'cbs'), ('cbs', 'cbs'), ('c', 'cbs')]
MOMS = [[1, 2, -1, 1], [2, -1, 0, 1], [0, 1, 2, -1], [1, 0, -2, 2], [-1, 1, 1, 2], [2, 1, 1, 0], [1, -2, 0, 1], [0, 2, 1, 1]]


def rpol_factory(seed):
    R = np.random.default_rng(seed)
    def rpol(t):
        B = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
    return R, rpol


def configs(sectors, npol, seed):
    R, rpol = rpol_factory(seed)
    out = []
    for (t1, t2) in sectors:
        for p in MOMS:
            for _ in range(npol):
                out.append((t1, rpol(t1), t2, rpol(t2), p))
    return out


def canon_rows(funcs, cfgs, ncomp=15):
    """complex canonical data -> real rows: for every config, component, part: [Re/Im of each function]"""
    vals = [[[WS.cround(z) for z in D.canon_vec(F, t1, u1, t2, u2, p)] for F in funcs] for (t1, u1, t2, u2, p) in cfgs]
    rows = []
    for v in vals:
        for c in range(ncomp):
            for part in (0, 1):
                row = []
                for k in range(len(funcs)):
                    re, im = v[k][c]
                    # complex unknown y = y_re + i y_im : Re(z y) = re y_re - im y_im ; Im(z y) = im y_re + re y_im
                    row += ([re, -im] if part == 0 else [im, re])
                rows.append(row)
    return rows


def independent(names, funcs, cfgs):
    """maximal C-independent subset (greedy in list order): pivot columns of one RREF of the realified system"""
    rows = canon_rows(funcs, cfgs)
    M = np.array([[WL2.WL.to_mod(x) for x in r] for r in rows], dtype=np.int64)
    R, piv = WL2.rref_restricted(M, M.shape[1], WL2.P1)
    ps = set(piv)
    keep = [k for k in range(len(funcs)) if 2 * k in ps]
    assert all((2 * k + 1 in ps) == (2 * k in ps) for k in range(len(funcs))), 'pivots not paired'
    return keep


def run(b=(1, -1, 2, 1), log=print):
    t0 = time.time()
    b = np.asarray(b, dtype=float)
    C = WC.K_dir_cands(b)
    names = list(C); funcs = [C[k] for k in names]
    log('   candidates %d (%.0f s)' % (len(names), time.time() - t0))
    cf1 = configs(SEC_M1, 2, 501)
    keep = independent(names, funcs, cf1)
    names = [names[k] for k in keep]; funcs = [funcs[k] for k in keep]
    log('   independent candidates %d (%.0f s)' % (len(names), time.time() - t0))
    qp = D.qpoly()
    QF = [D.Qd(F, qp) for F in funcs]
    cf0 = configs(SEC_0, 2, 502)
    rows = canon_rows(QF, cf0)
    log('   Q images on %d configs, %d rows (%.0f s)' % (len(cf0), len(rows), time.time() - t0))
    ker, rk = WL2.nullspace_rational(rows)
    log('   rank of Q on candidates %d, closed directions (real) %d (%.0f s)' % (rk, len(ker), time.time() - t0))
    # sector parts of S(K_b): must be in the span of the candidates and closed
    SK = DF.S_K(b)
    sec = {d: DF.sector(SK, d) for d in ('perp', 'lam', 'VPsi')}
    res = {'candidates': len(C), 'independent': len(names), 'rank Q': rk, 'closed (real)': len(ker), 'seconds': 0}
    # coordinates of the sector parts on the independent candidates
    rows_s = canon_rows(funcs + [sec[d] for d in ('perp', 'lam', 'VPsi')], cf1)
    nn = 2 * len(funcs)
    # solve funcs . y = sector_d (real system): columns of funcs, rhs the sector part (complex -> real rows)
    secco = {}
    for j, d in enumerate(('perp', 'lam', 'VPsi')):
        A = [r[:nn] for r in rows_s]
        rhs = [r[nn + 2 * j] for r in rows_s]          # Re part of the column 'sector_d . (1 + 0 i)' row-wise: re/im split
        sol = WL2.solve_sep(A, [rhs], nn, [], second_prime=False)
        secco[d] = sol['consistent'][0]
    res['sector parts in span of candidates'] = secco
    QS = {d: max(abs(z) for (t1, u1, t2, u2, p) in cf0[:60] for z in D.canon_vec(D.Qd(sec[d], qp), t1, u1, t2, u2, p)) for d in sec}
    res['max |Q S(K)_d|'] = {d: float(v) for d, v in QS.items()}
    # describe the closed directions: complex combinations (pairs re/im of the real kernel)
    dirs = []
    for v in ker:
        comb = {}
        for k, nm in enumerate(names):
            re, im = v[2 * k], v[2 * k + 1]
            if re or im:
                comb[nm] = '%s%s' % (str(re) if re else '', ('%+si' % str(im)) if im else '') if (re and im) else (str(re) if re else '%si' % str(im))
        dirs.append(comb)
    res['closed directions (real kernel vectors)'] = dirs
    res['seconds'] = round(time.time() - t0, 1)
    store = {'names': names, 'ker': [[str(x) for x in v] for v in ker], 'b': b.tolist()}
    json.dump(store, open(os.path.join(OUTW, 'GK_closed.json'), 'w'))
    return res


def closed_functionals(b=(1, -1, 2, 1)):
    """the closed directions as PFs (complex combinations y_re + i y_im of the stored candidate names)"""
    st = json.load(open(os.path.join(OUTW, 'GK_closed.json')))
    assert np.allclose(st['b'], b)
    C = WC.K_dir_cands(np.asarray(b, dtype=float))
    out = []
    for v in st['ker']:
        v = [Fraction(x) for x in v]
        F = D.PF()
        for k, nm in enumerate(st['names']):
            c = complex(float(v[2 * k]), float(v[2 * k + 1]))
            if c != 0:
                F = F + C[nm].scale(c)
        out.append(F)
    return out


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A_GK.json'), 'w'), indent=1, default=str)
    print(json.dumps({k: v for k, v in r.items() if k != 'closed directions (real kernel vectors)'}, indent=1, default=str))
    for d in r['closed directions (real kernel vectors)']:
        print(d)
