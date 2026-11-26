"""entries of the Konishi weight-3 run (records): c-sector two-body fitted on sigma_1 = sum_mu (d_mu c, Gamma(xi',lam)_mu),
sigma_2 = sum_mu (c, d_mu Gamma(xi',lam)_mu); t-sector two-body: zero or not per sector"""
import json, os, sys, numpy as np, sympy as sp
from fractions import Fraction
import hk2 as H
H.activate('new')
import hk2_ops as HO
SB = [np.asarray(m) for m in HO.S1.SB]
OUT = os.path.join(H.OUTD, 'w2')
which, tn = sys.argv[1], sys.argv[2]
d = json.load(open(os.path.join(OUT, 'S3_k3_%s_%s_records.json' % (which, tn))))
if which == 'w1pair':
    p = json.load(open(os.path.join(OUT, 'S3_rank1_pair.json'))); xip = 2 * np.array([complex(sp.sympify(z)) for z in p['xip']])
else:
    xip = np.asarray(H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1)))
rows, rhs = [], []
tz = {}
for r in d['records']:
    two = [complex(float(Fraction(x)), float(Fraction(y))) for x, y in r['two']]
    if r['kind'] == 'c':
        u = np.array([complex(z) for z in r['legs'][2]]); k1 = np.array(r['legs'][1]); k2 = np.array(r['legs'][3])
        g = np.array([xip @ SB[mu] @ u for mu in range(4)])
        rows.append([1j * (k1 @ g), 1j * (k2 @ g)]); rhs.append(two)
    else:
        s = tuple(r['sect']); tz[str(s)] = max(tz.get(str(s), 0.0), max(abs(z) for z in two))
A = np.array(rows); B = np.array(rhs)
X, *_ = np.linalg.lstsq(A, B, rcond=None)
res = float(np.abs(A @ X - B).max())
out = {'c-sector fit (sigma_1, sigma_2) per channel (1, log2, log3, log5, log7)': [[str(np.round(X[i, c], 9)) for c in range(5)] for i in range(2)],
       'fit residual': res, 'scale': float(np.abs(B).max()), 't-sector two-body max |value| per sector': tz}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(OUT, 'S3_k3_%s_%s_entries.json' % (which, tn)), 'w'), indent=1)
