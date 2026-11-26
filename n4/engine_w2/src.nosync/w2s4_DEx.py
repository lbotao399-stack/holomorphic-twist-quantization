"""(Delta, eta) extension configurations: the sectors (cb,lam+-), (cbs,lams+-) with k = 1, 2 of the same per-sector streams (config_list2,
seed 91), the configurations already in DE_p0of1.json skipped (the KX analogue needed six extra per sector of one group, t_w2s4_KXsat2)."""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2s4_eng as S4, w2s4_run as RUN, w2_run_eng1 as R1, w2eng as WE
SEC = [('cb', 'lamP'), ('cb', 'lamM'), ('cbs', 'lamsP'), ('cbs', 'lamsM')]
secs, fn, seed, npl = RUN.JOBS['DE']
npx = RUN.npol_of(secs, *npl)
for s in SEC:
    npx[s] = 3
have = {(key, r['mi'], r['k']) for key, rr in S4.merge('DE', 1).items() for r in rr}
path = os.path.join(WE.OUT, 'DEx_p0of1.json')
data = json.load(open(path)) if os.path.exists(path) else {}
done = {(key, r['mi'], r['k']) for key, rr in data.items() for r in rr}
for (key, mi, k, p, u1, u2) in sorted(S4.config_list2(secs, R1.MOMS, npx, seed), key=lambda c: c[2]):
    if (key, mi, k) in have or (key, mi, k) in done or tuple(key.split('|')) not in SEC:
        continue
    t1, t2 = key.split('|')
    t0 = time.time()
    v = fn([WE.leg(t1, u1, p), WE.leg(t2, u2, -p)])
    data.setdefault(key, []).append({'mi': mi, 'k': k, 'p': [int(x) for x in p], 'u1': [[z.real, z.imag] for z in u1],
                                     'u2': [[z.real, z.imag] for z in u2], 'val': {kk: WE.v5(vv) for kk, vv in v.items()}})
    json.dump(data, open(path + '.tmp', 'w')); os.replace(path + '.tmp', path)
    print('  DEx %s mi %d k %d %.1f s' % (key, mi, k, time.time() - t0), flush=True)
print('JOB DEx done', flush=True)
