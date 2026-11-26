"""Lane W2, task A2: F_1^(1)(K_b) on two legs in frame Psi with position-dependent candidates.
Equation (arity one):  Q F1(K_b) + {F1^(0), S(K_b)} = Ob1(K_b)   (two legs; F1^(0)|_2 = 27/16 int(d*A_V, d*A_V)).
Ob1(K_b): engine canonical data (alpha, beta^mu, gamma^{rs}) of the defect cycles along K_b (w2_run_eng4.py; Taylor blocks of
v(y) = (y,y)b - 2(b,y)y with the cbar terms and s_{K_b}Psi = 4 int (cbar, iota_b A|_V)).
Ansatz: F1(K_b) = -4 (b,x) N o j + sum_k c_k C_k, C_k the b-linear covariant degree -1 functionals of total Weyl weight 3 with
position degree <= 1 (list below); the solution is exact iff the residual vanishes on every configuration (all canonical
components).  The x-linear part -4(b,x) N o j = -(b,x) F1(Delta)|_{theta=0} (div v = -8 (b,x))."""
import os, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2dens as D
import w2dfun as DF
import w2sym as WS
import w2lin as WL
import hk2_tasks as T1
import w2_xieta as XE
import w2_run_eng4 as R4
OUTW = os.path.join(H.OUTD, 'w2')
SB, SS = DF.SB, DF.SS
EPS4 = np.zeros((4, 4, 4, 4))
import itertools
for perm in itertools.permutations(range(4)):
    sgn = 1
    p = list(perm)
    for i in range(4):
        for j in range(i + 1, 4):
            if p[i] > p[j]:
                sgn = -sgn
    EPS4[perm] = sgn
KEYS = ['0', '0b0', '0b1', '0b2', '0b3'] + ['0g%d%d' % (r, s) for r in range(4) for s in range(r, 4)]


def cands(b):
    b = np.asarray(b, dtype=float)
    I = np.eye(4)
    C = {}
    def pf(mono, s1, s2, blk):
        F = D.PF(); F.add(mono, s1, s2, blk); return F
    # x^0: (cbar, iota_b A_V), (cbar, iota_b A_perp) is excluded by SU(4)
    M = np.zeros((1, 10), complex); M[0, :4] = b
    C['(cb, b.A_V)'] = pf((), 'cb', 'A', D.const_blk(M))
    # x^1 terms: sum_mu x^mu [blocks]
    def xsum(fn_mu, s1, s2):
        F = D.PF()
        for mu in range(4):
            F.add((mu,), s1, s2, fn_mu(mu))
        return F
    def AA(mat_mu):
        return lambda mu: D.const_blk(mat_mu(mu))
    def blkAV(mu, kind):
        X = np.zeros((10, 10), complex)
        if kind == 'bx(A.A*)':
            X[:4, :4] = b[mu] * np.eye(4)
        elif kind == '(b.A)(x.A*)':
            X[:4, :4] = np.outer(b, I[mu])
        elif kind == '(x.A)(b.A*)':
            X[:4, :4] = np.outer(I[mu], b)
        elif kind == 'eps(b,x,A,A*)':
            X[:4, :4] = np.einsum('n,abn->ab', b, EPS4[:, :, mu, :].transpose(0, 1, 2)) if False else \
                np.array([[sum(EPS4[n, mu, a, c] * b[n] for n in range(4)) for c in range(4)] for a in range(4)])
        elif kind == 'bx(Ap.Ap*)':
            X[4:, 4:] = b[mu] * np.eye(6)
        return X
    for kind in ('bx(A.A*)', '(b.A)(x.A*)', '(x.A)(b.A*)', 'eps(b,x,A,A*)', 'bx(Ap.Ap*)'):
        C[kind] = xsum(lambda mu, kind=kind: D.const_blk(blkAV(mu, kind)), 'A', 'As')
    # lambda sectors (both chiralities through projectors)
    G5 = np.asarray(H.E.G5S, complex)
    PP = 0.5 * (np.eye(16) + G5); PM = 0.5 * (np.eye(16) - G5)
    for ch, Pr in (('+', PP), ('-', PM)):
        C['bx(lam,lam*)' + ch] = xsum(lambda mu, Pr=Pr: D.const_blk(b[mu] * Pr), 'l', 'ls')
        def rr(mu, Pr=Pr):
            # sum_nu b_nu x_mu (lam, rho_nu rho_mu lam*) - (mu<->nu) : antisymmetric part; rho on Sigma^* then Sigma
            X = sum(b[nu] * (SB[nu] @ SS[mu] - SB[mu] @ SS[nu]) for nu in range(4))   # (lam, rho_nu rho_mu lam*) antisym.
            return D.const_blk(Pr @ X)
        C['b_[nu x_mu](lam,rho rho lam*)' + ch] = xsum(rr, 'l', 'ls')
    C['bx(c,c*)'] = xsum(lambda mu: D.const_blk(b[mu] * np.eye(1)), 'c', 'cs')
    C['bx(cb,cb*)'] = xsum(lambda mu: D.const_blk(b[mu] * np.eye(1)), 'cb', 'cbs')
    # (cbar, A_V) with one derivative on A (k2) and position x^mu
    def cbA(mu, kind):
        def blk(k1, k2):
            M = np.zeros((1, 10), complex)
            ik = 1j * np.asarray(k2[:4], dtype=complex)
            for s in range(4):
                if kind == '(x.b)(d.A)':
                    M[0, s] = b[mu] * ik[s]
                elif kind == '(x.d)(b.A)':
                    M[0, s] = ik[mu] * b[s]
                elif kind == '(x.A)(b.d)':
                    M[0, s] = (s == mu) * complex(b @ ik)
                elif kind == 'eps(x,b,d,A)':
                    M[0, s] = sum(EPS4[mu, n, r, s] * b[n] * ik[r] for n in range(4) for r in range(4))
            return M
        return blk
    for kind in ('(x.b)(d.A)', '(x.d)(b.A)', '(x.A)(b.d)', 'eps(x,b,d,A)'):
        C['cb.' + kind] = xsum(lambda mu, kind=kind: cbA(mu, kind), 'cb', 'A')
    return C


def run(log=print, b=R4.BK):
    t0 = time.time()
    data = json.load(open(os.path.join(OUTW, 'ob1K.json')))
    qp = D.qpoly()
    g0 = D.gpoly(lambda mm: T1.F_dsAdsA(mm), 0)
    SK = DF.S_K(b)
    B0 = D.brd(g0, 0, SK).scale(27 / 16)
    Nx = D.PF()
    for mu in range(4):
        Nx = Nx + XE.N_j().times_x(mu).scale(-4 * b[mu])
    QN = D.Qd(Nx, qp)
    C = cands(b)
    QC = {k: D.Qd(F, qp) for k, F in C.items()}
    names = list(C)
    log('   K columns built %.0f s' % (time.time() - t0))
    rows, rhs = [], [[] for _ in range(5)]
    resid0 = {}
    for key, recs in data.items():
        t1, t2 = key.split('|')
        mx = 0.0
        for r in recs:
            u1 = np.array([complex(a, bb) for a, bb in r['u1']]); u2 = np.array([complex(a, bb) for a, bb in r['u2']])
            p = r['p']
            ob = [[(Fraction(a), Fraction(bb)) for a, bb in r['val'][k]] for k in KEYS]
            cb0 = [WS.cround(z) for z in D.canon_vec(B0, t1, u1, t2, u2, p)]
            cN = [WS.cround(z) for z in D.canon_vec(QN, t1, u1, t2, u2, p)]
            cc = [[WS.cround(z) for z in D.canon_vec(QC[k], t1, u1, t2, u2, p)] for k in names]
            for c in range(len(KEYS)):
                # sum_k y_k Q C_k = Ob1 - {F0,S} - Q(-4(b,x)N)   (complex, logs: Ob1 components)
                for part in (0, 1):
                    row = []
                    for k in range(len(names)):
                        qr, qi = cc[k][c]
                        row += ([qr, -qi] if part == 0 else [qi, qr])
                    rows.append(row)
                    for bidx in range(5):
                        val = ob[c][bidx][part]
                        if bidx == 0:
                            val -= (cb0[c][part] + cN[c][part])
                        rhs[bidx].append(val)
                tot = complex(float(ob[c][0][0]), float(ob[c][0][1])) - complex(float(cb0[c][0]), float(cb0[c][1])) - \
                    complex(float(cN[c][0]), float(cN[c][1]))
                mx = max(mx, abs(tot))
        resid0[key] = mx
    log('   residual of the x-linear ansatz alone (rational part) per sector: %s' % resid0)
    nk = []
    for nm in names:
        nk += [nm + '.re', nm + '.im']
    res = WL.solve_conditions(rows, rhs, 0, nk)
    out = {'residual of -4(b,x) N o j alone (max per sector, rational part)': resid0,
           'consistent per log component': dict(zip(XE.LOGN, res['consistent'])), 'rank': res['rank'],
           'unknowns (real)': len(nk), 'equations (real)': len(rows), 'seconds': round(time.time() - t0, 1)}
    out['solution / conditions'] = [{'lhs': {k: str(v) for k, v in cf.items()}, 'rhs': {XE.LOGN[i]: str(rh[i]) for i in range(5) if rh[i]}}
                                    for cf, rh in res['conditions']]
    return out


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A2_F1K.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
