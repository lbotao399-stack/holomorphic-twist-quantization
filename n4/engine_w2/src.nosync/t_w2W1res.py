"""Is W1's joint residual X = int cbar d_mu( Gamma(xi, rho(e_mu) eta)^J A_J ) (eta in S_- (x) W, xi in S_+ (x) W) Q_Psi-exact
on two legs (generic degree -2 psi of position degree <= 1)?  Tree-only test on random configurations of every sector."""
import numpy as np, json
from fractions import Fraction
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2_xieta as XE, w2sym as WS, w2lin as WL, w2_run_eng1 as R1, w2_run_eng2 as R2_
SB, SS = DF.SB, DF.SS
xi, eta = R1.XI['P1'], R2_.ETA['M1']
G = np.array([[xi @ SB[4 + J] @ SS[mu] @ eta for J in range(6)] for mu in range(4)])     # Gamma(xi, rho_mu eta)^J
print('max |Gamma(xi,rho_mu eta)_perp|', np.abs(G).max())
def blk(k1, k2):
    M = np.zeros((1, 10), complex)
    for J in range(6):
        M[0, 4 + J] = sum(G[mu, J] * 1j * k2[mu] for mu in range(4))
    return M
X = D.PF(); X.add((), 'cb', 'A', blk)
qp = D.qpoly()
labels = XE.psi_labels()
R = np.random.default_rng(12)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
rows, rhs = [], []
for (t1, t2) in R1.BOS:
    n = 30 if t1.startswith('lam') else 12
    for _ in range(n):
        u1, u2 = rpol(t1), rpol(t2); p = R1.MOMS[R.integers(0, 6)]
        xv = [WS.cround(z) for z in D.canon_vec(X, t1, u1, t2, u2, p)[:5]]
        qv = [[WS.cround(z) for z in row] for row in XE.psi_canon_rows(qp, labels, t1, u1, t2, u2, p)]
        for c in range(5):
            for part in (0, 1):
                row = []
                for qrow in qv:
                    qr, qi = qrow[c]
                    row += ([qr, -qi] if part == 0 else [qi, qr])
                rows.append(row); rhs.append(xv[c][part])
res = WL.solve_conditions(rows, [rhs], 2 * len(labels), [])
print('rows', len(rows), 'aux', 2 * len(labels), 'rank aux', res['rank_aux'], 'X exact (consistent):', res['consistent'])
json.dump({'rows': len(rows), 'rank aux': res['rank_aux'], 'exact': res['consistent']}, open('../out.nosync/w2/t_w2W1res.json', 'w'))
