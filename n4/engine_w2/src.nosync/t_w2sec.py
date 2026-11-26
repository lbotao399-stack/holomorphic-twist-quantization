"""closedness of the sector parts of S_Psi(x) in frame Psi (two legs, position dependence included): Delta, M, P, K"""
import numpy as np, json
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF
qp = D.qpoly()
LT = ['AV', 'AW', 'AsV', 'AsW', 'lamP', 'lamM', 'lamsP', 'lamsM', 'c', 'cs', 'cb', 'cbs']
R = np.random.default_rng(4)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
def mx(F):
    m = 0
    for t1 in LT:
        for t2 in LT:
            m = max(m, max(abs(z) for z in D.canon_vec(F, t1, rpol(t1), t2, rpol(t2), R.integers(-2, 3, size=4))))
    return m
b = np.array([1, -1, 2, 1])
Om = np.array([[0, 1, -2, 1], [-1, 0, 1, 2], [2, -1, 0, -1], [-1, -2, 1, 0]])
out = {}
for nm, S in (('Delta', DF.S_Delta()), ('M', DF.S_M(Om)), ('P', DF.S_P(b)), ('K', DF.S_K(b))):
    sK = None
    for d in ('perp', 'lam', 'V', 'cb', 'VPsi'):
        out['%s %s' % (nm, d)] = mx(D.Qd(DF.sector(S, d), qp))
    if nm == 'K':
        sk = DF.from_terms(H.sK_term(b))
        out['K VPsi + s_K Psi'] = mx(D.Qd(DF.sector(S, 'VPsi') + sk, qp))
        out['K s_K Psi alone'] = mx(D.Qd(sk, qp))
for k, v in out.items():
    print(k, v)
json.dump(out, open('../out.nosync/w2/t_w2sec.json', 'w'), indent=1)
