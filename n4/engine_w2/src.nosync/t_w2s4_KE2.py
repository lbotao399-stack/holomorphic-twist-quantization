"""is Ob2(K_e0, eta) zero?  ke_density (all parts) on (lamP, AsW) with eta_w, and on (AV, lamsP) with the generic eta ETA['P1']"""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE, w2s4_KE as KE, w2_run_eng1 as R1, w2s4_run as RUN
OUT = os.path.join(H.OUTD, 'w2')
R = WE.Rng(41); out = {}
for (t1, t2), eta, nm in [(('lamP', 'AsW'), KE.eta_w(), 'eta_w'), (('AV', 'lamsP'), np.asarray(RUN.ETA['P1']), 'ETA_P1')]:
    p = np.asarray(R1.MOMS[0])
    L = [WE.leg(t1, R.pol(t1), p), WE.leg(t2, R.pol(t2), -p)]
    t0 = time.time()
    v = KE.ke_density(L, KE.BK0, eta)
    mx = {}
    for k, vec in v.items():
        m = max(abs(a[0]) + abs(a[1]) for a in vec)
        if m:
            mx[k] = str(m)
    out['%s|%s %s' % (t1, t2, nm)] = {'nonzero components': mx, 'seconds': round(time.time() - t0, 1)}
    print(out, flush=True)
json.dump(out, open(os.path.join(OUT, 't_w2s4_KE2.json'), 'w'), indent=1)
