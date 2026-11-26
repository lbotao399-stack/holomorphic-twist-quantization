"""which sectors lack configurations for the EE psi block: rank with +6 configurations per sector of one group"""
import json, os
import numpy as np
import hk2 as H
H.activate('new')
import w2s4_EE as EE, w2s4_psi as PS, w2s4_lin as L4, w2s4_eng as S4, w2_run_eng1 as R1, w2s4_KX as KXM, w2dens as D
cols = {'qp': KXM.cached('qpoly', D.qpoly), 'known': {}, 'theta': {}}
labs = PS.labels(EE.FAM); tn = []
base = []
for (key, mi, k, p, u1, u2) in EE.cfg_list('EE_PM'):
    t1, t2 = key.split('|')
    base.append(((t1, u1, t2, u2, p), None, EE.config_rows(cols, labs, (t1, u1, t2, u2, p), tn, known=False)))
def rank(recs):
    blocks, rhs = EE.assemble(cols, labs, recs, tn)
    return L4.solve_blocks(blocks, [rhs[0]], len(labs), tn, primes=(L4.P1,))['rank_aux']
out = {'base': rank(base)}
Rr = S4.WE.Rng(778)
groups = {'small': [s for s in R1.BOS if s[0] in ('c', 'cb', 'cbs') or s[1] in ('c', 'cb', 'cbs')],
          'A': [s for s in R1.BOS if s[0] in ('AV', 'AW') and s[1] in ('AsV', 'AsW')],
          'lam': [s for s in R1.BOS if s[0].startswith('lam')]}
for g, secs in groups.items():
    extra = []
    for (t1, t2) in secs:
        for mi in range(6):
            u1, u2 = Rr.pol(t1), Rr.pol(t2); p = np.asarray(R1.MOMS[mi])
            extra.append(((t1, u1, t2, u2, p), None, EE.config_rows(cols, labs, (t1, u1, t2, u2, p), tn, known=False)))
    out['+6 per sector ' + g] = rank(base + extra)
    for (t1, t2) in secs:
        ex1 = [e for e in extra if (e[0][0], e[0][2]) == (t1, t2)]
        out['+6 in %s|%s only' % (t1, t2)] = rank(base + ex1)
    print(out, flush=True)
json.dump(out, open(os.path.expanduser('~/N4_BV_HK2/engine_a/out.nosync/w2/t_w2s4_EEsat2.json'), 'w'), indent=1)
