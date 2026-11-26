"""driver check with nonzero values: w2s4_KE.ke_density with the second generator replaced by the translation-invariant xi block
({'0': gen_odd(XI)}, no position blocks) == w2s4_KXe.kx_density_c (the (K_b, xi) engine data rule), sector (AV, lamsP)."""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE, w2s4_KE as KE, w2s4_KXe as KXE, w2_run_eng1 as R1, w2_run_eng5 as R5, w2_run_eng6 as E6
SA = H.SA
OUT = os.path.join(H.OUTD, 'w2')
R = WE.Rng(51)
p = np.asarray(R1.MOMS[0])
L = [WE.leg('AV', R.pol('AV'), p), WE.leg('lamsP', R.pol('lamsP'), -p)]
G = SA.gen_odd(np.asarray(R1.XI['P1']), name='xiKX')
orig = E6.gens_eta
E6.gens_eta = lambda eta, tag: {'0': G}
t0 = time.time()
a = KE.ke_density(L, R5.BK, None)
E6.gens_eta = orig
b = KXE.kx_density_c(L, R5.BK, GP=G)
d = max(abs(x[0] - y[0]) + abs(x[1] - y[1]) for k in b for x, y in zip(a[k], b[k]))
v = max(abs(x[0]) + abs(x[1]) for k in b for x in b[k])
extra = max((abs(x[0]) + abs(x[1]) for k in a if k.startswith('0d') for x in a[k]), default=0)
out = {'max |ke - kx|': float(d), 'max |value|': float(v), 'delta components (must be 0 here)': float(extra),
       'pass': d == 0 and v > 0 and extra == 0, 'seconds': round(time.time() - t0, 1)}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(OUT, 't_w2s4_KE3.json'), 'w'), indent=1)
