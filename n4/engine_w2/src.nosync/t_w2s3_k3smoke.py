"""smoke test for w2s3_k3: tree identities Lambda_0 X_V = B_V on (lam,lam), Q X_V on (c,lam) = (d c, Gamma(xi',lam)), Q Omega' = 0,
c-sector arity-zero two-body on one configuration, timing"""
import time, numpy as np
import w2s3_k3 as M
T, H = M.T, M.H
SB = M.SB
xi0 = T.XI_P; xip = H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
t0 = time.time()
S = M.Setup(xi0, xip)
print('symbols %.1f s' % (time.time() - t0), flush=True)
R = np.random.default_rng(1)
BV, XV = S.BV(), S.XV()
LXV = M.D.brd(S.gx, 0, XV); QXV = M.D.Qd(XV, S.qp)
for (t1, t2) in (('lamM', 'lamM'), ('lamP', 'lamP'), ('lamP', 'lamM')):
    u1, u2 = M.rpol(R, t1), M.rpol(R, t2); k1, k2 = M.rmom(R), M.rmom(R)
    print(t1, t2, 'LXV', M.pf_eval(LXV, t1, u1, k1, t2, u2, k2), 'BV', M.pf_eval(BV, t1, u1, k1, t2, u2, k2))
for t2 in ('lamM', 'lamP'):
    u2 = M.rpol(R, t2); k1, k2 = M.rmom(R), M.rmom(R)
    pred = sum(1j * k1[mu] * (np.asarray(xip) @ SB[mu] @ u2) for mu in range(4))
    print('c', t2, 'QXV', M.pf_eval(QXV, 'c', np.array([1]), k1, t2, u2, k2), 'sum_mu i k1_mu Gamma(xi\',u)_mu', pred)
Om, words = S.omega(np.eye(6, dtype=complex))
QOm = M.D.Qd(Om, S.qp)
u2 = M.rpol(R, 'lamM'); k1, k2 = M.rmom(R), M.rmom(R)
print('Q Omega on (c,lamM):', M.pf_eval(QOm, 'c', np.array([1]), k1, 'lamM', u2, k2))
t1 = time.time()
v = M.engine_full(words, None, [('c', np.array([1. + 0j]), k1), ('lamM', u2, k2)], arity0=True)
print('arity-0 two-body full value', [str(x) for x in v], '%.1f s' % (time.time() - t1))
pred = sum(1j * k1[mu] * (np.asarray(xip) @ SB[mu] @ u2) for mu in range(4)); pred2 = sum(1j * k2[mu] * (np.asarray(xip) @ SB[mu] @ u2) for mu in range(4))
print('structures sigma1 (d c Gamma), sigma2 (c d Gamma):', pred, pred2)
t1 = time.time()
v = M.engine_full(words, ('xi', S.xi0), [('lamM', M.rpol(R, 'lamM'), k1), ('lamM', M.rpol(R, 'lamM'), k2)])
print('xi two-body (lamM,lamM)', [str(x) for x in v], '%.1f s' % (time.time() - t1))
