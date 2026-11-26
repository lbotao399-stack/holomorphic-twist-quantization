"""which sectors lack configurations for the KX psi block: rank of [engine configs + extra configs of one sector group]"""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2s4_KX as KX, w2s4_psi as PS, w2s4_lin as L4, w2s4_eng as S4, w2_run_eng1 as R1
cols = KX.tree()
labs = PS.labels(KX.FAM); tn = list(cols['theta'])
base = []
for (key, mi, k, p, u1, u2) in KX.all_configs():
    t1, t2 = key.split('|')
    base.append(((t1, u1, t2, u2, p), None, KX.config_rows(cols, labs, (t1, u1, t2, u2, p), tn)))
def rank(recs):
    blocks, rhs = KX.assemble(cols, labs, recs, tn)
    s = L4.solve_blocks(blocks, [rhs[0]], len(labs), tn, primes=(L4.P1,))
    return s['rank_aux'], s['rank']
out = {'base': rank(base)}
Rr = S4.WE.Rng(777)
groups = {'cb|lam': [('cb', 'lamP'), ('cb', 'lamM')], 'cbs|lams': [('cbs', 'lamsP'), ('cbs', 'lamsM')],
          'A|lams': [('AV', 'lamsP'), ('AV', 'lamsM'), ('AW', 'lamsP'), ('AW', 'lamsM')],
          'lam|As': [('lamP', 'AsV'), ('lamP', 'AsW'), ('lamM', 'AsV'), ('lamM', 'AsW')]}
for g, secs in groups.items():
    extra = []
    for (t1, t2) in secs:
        for mi in range(6):
            u1, u2 = Rr.pol(t1), Rr.pol(t2); p = np.asarray(R1.MOMS[mi])
            extra.append(((t1, u1, t2, u2, p), None, KX.config_rows(cols, labs, (t1, u1, t2, u2, p), tn)))
    out['+6 per sector ' + g] = rank(base + extra)
    print(out, flush=True)
json.dump(out, open(os.path.expanduser('~/N4_BV_HK2/engine_a/out.nosync/w2/t_w2s4_KXsat2.json'), 'w'), indent=1)
