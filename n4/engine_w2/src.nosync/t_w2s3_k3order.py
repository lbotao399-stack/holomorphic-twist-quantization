"""diagnostic: chain-order convention of the (A_perp, A_V) two-body outputs; recompute ups per order on the stored legs and re-solve"""
import json, os, sys, numpy as np
from fractions import Fraction
import w2s3_k3 as M
T, H, C, K = M.T, M.H, M.C, M.K
M.HO.setup()
OUT = os.path.expanduser('~/N4_BV_HK2/engine_a/out.nosync/w2')
tn = sys.argv[1] if len(sys.argv) > 1 else 'K'
d = json.load(open(os.path.join(OUT, 'S3_k3_generic_%s_records.json' % tn)))
recs = d['records']
xi0 = np.asarray(T.XI_P); xip = np.asarray(H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1)))
Tm = np.eye(6, dtype=complex) if tn == 'K' else np.diag([1, -1, 0, 0, 0, 0]).astype(complex)
words = []
for I in range(6):
    for J in range(6):
        if Tm[I, J] != 0:
            words.append((Tm[I, J], M.HK.e6(I), M.HK.rho_xi(M.HK.e6(J), xip)))
            words.append((Tm[I, J], M.HK.e6(J), M.HK.rho_xi(M.HK.e6(I), xip)))
def Cz(z): return complex(z)
def ups_order(legs, ch):
    acc = C.vzero()
    for coef, wa, zb in words:
        acc = C.vadd(acc, C.vscale(K.ups(('xi', xi0), ('AW', wa, None), ('lamP', zb, None), legs)['fin'], C.g(coef)))
    return complex(float(acc[ch][0]), float(acc[ch][1]))
per = {}
for n, r in enumerate(recs):
    if tuple(r['sect']) != ('AW', 'AV'):
        continue
    u1 = np.array([Cz(z) for z in r['legs'][0]]); k1 = np.array(r['legs'][1]); u2 = np.array([Cz(z) for z in r['legs'][2]]); k2 = np.array(r['legs'][3])
    L1 = [('AW', u1, k1), ('AV', u2, k2)]; L2 = [('AV', u2, k2), ('AW', u1, k1)]
    per[n] = {ch: (ups_order(L1, ch), ups_order(L2, ch)) for ch in (0, 2)}
def piece(r):
    t1, t2 = r['sect']; d3 = Cz(r['d3'])
    if r['kind'] != 't': return [0, 0, 0]
    if t1.startswith('lam') and t2.startswith('lam'): return [d3, 0, 0]
    if (t1, t2) == ('AW', 'AV'): return [0, d3, 0]
    if (t1, t2) == ('AW', 'AW'): return [0, 0, d3]
    return [0, 0, 0]
for (a, b) in ((1, 1), (1, -1), (1, 0), (0, 1), (2, 0), (0, 2)):
    for ch, chn in ((0, '1'), (2, 'log3')):
        A, rhs = [], []
        for n, r in enumerate(recs):
            row = [Cz(z) for z in r['img']] + [Cz(r['bv'])] + piece(r)
            two = [complex(float(Fraction(x)), float(Fraction(y))) for x, y in r['two']]
            t12 = Cz(r['tree']['T12'])
            val = two[ch] + ({0: 79 / 12, 2: -1}[ch]) * t12
            if n in per:
                o1, o2 = per[n][ch]
                val = val - two[ch] + a * o1 + b * o2
            A.append(row); rhs.append(val)
        A = np.array(A); rhs = np.array(rhs)
        x, *_ = np.linalg.lstsq(A, rhs, rcond=None)
        print('(a,b) = (%d,%d) channel %s: residual %.3e / %.1f, beta = %s' % (a, b, chn, np.abs(A @ x - rhs).max(), np.abs(rhs).max(), np.round(x[-4], 6)), flush=True)
