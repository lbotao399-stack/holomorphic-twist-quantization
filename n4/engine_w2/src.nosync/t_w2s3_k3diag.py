"""diagnostic: localise the inconsistency of the K-block two-letter class equation by sector subsets (float least squares)"""
import json, os, sys, numpy as np
from fractions import Fraction
OUT = os.path.expanduser('~/N4_BV_HK2/engine_a/out.nosync/w2')
tn = sys.argv[1] if len(sys.argv) > 1 else 'K'
d = json.load(open(os.path.join(OUT, 'S3_k3_generic_%s_records.json' % tn)))
recs = d['records']
LOGN = ['1', 'log2', 'log3', 'log5', 'log7']
def C(z): return complex(z) if not isinstance(z, str) else complex(z.replace(' ', ''))
def piece(r):
    t1, t2 = r['sect']; d3 = C(r['d3'])
    if r['kind'] != 't': return [0, 0, 0]
    if t1.startswith('lam') and t2.startswith('lam'): return [d3, 0, 0]
    if (t1, t2) == ('AW', 'AV'): return [0, d3, 0]
    if (t1, t2) == ('AW', 'AW'): return [0, 0, d3]
    return [0, 0, 0]
def system(sel, ch):
    A, b = [], []
    for r in recs:
        if not sel(r): continue
        row = [C(z) for z in r['img']] + [C(r['bv'])] + piece(r)
        two = [complex(float(Fraction(x)), float(Fraction(y))) for x, y in r['two']]
        t12 = C(r['tree']['T12'])
        val = {'1': two[0] + 79 / 12 * t12, 'log2': two[1] + t12, 'log3': two[2] - t12, 'log5': two[3], 'log7': two[4]}[ch]
        A.append(row); b.append(val)
    return np.array(A), np.array(b)
def resid(sel, ch):
    A, b = system(sel, ch)
    if len(b) == 0: return None
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    return float(np.abs(A @ x - b).max()), float(np.abs(b).max()), len(b), x
secs = sorted({tuple(r['sect']) for r in recs})
for ch in ('1', 'log3'):
    print('channel', ch, 'all:', resid(lambda r: True, ch)[:3])
    for s in secs:
        print('   drop', s, resid(lambda r, s=s: tuple(r['sect']) != s, ch)[:3], '  only', s, resid(lambda r, s=s: tuple(r['sect']) == s, ch)[:3])
A, b = system(lambda r: r['kind'] == 'c', '1')
x, *_ = np.linalg.lstsq(A, b, rcond=None)
print('c-sector alone residual', float(np.abs(A @ x - b).max()))
