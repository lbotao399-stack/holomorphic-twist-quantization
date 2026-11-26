import numpy as np, time
import w2_dxi as DXm
D = DXm.D
t0 = time.time()
qp = D.qpoly()
labs = DXm.labels()
print('labels', len(labs))
R = np.random.default_rng(1)
B1 = DXm.H.E.BASIS['AV']; B2 = DXm.H.E.BASIS['lamsP']
u1 = sum(R.integers(-2, 3) * np.asarray(v) for v in B1).astype(complex); u2 = sum(R.integers(-2, 3) * np.asarray(v) for v in B2).astype(complex)
rows = DXm.rows_psi(qp, labs, 'AV', u1, 'lamsP', u2, [1, 2, -1, 1])
print('psi rows shape', rows.shape, 'nonzero', int((np.abs(rows) > 1e-12).sum()), round(time.time() - t0, 1))
# one engine config as a smoke test of ob_dxi
L = [DXm.WE.leg('AV', u1, np.array([1, 2, -1, 1])), DXm.WE.leg('lamsP', u2, -np.array([1, 2, -1, 1]))]
v = DXm.ob_dxi(L)
print('engine ob keys', list(v)[:6], 'alpha', v['0'][0], round(time.time() - t0, 1))
