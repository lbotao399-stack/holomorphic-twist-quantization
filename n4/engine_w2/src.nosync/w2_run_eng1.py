"""Lane W2 engine data, step 1: translation-invariant arity-two pairs in frame Psi (pm, pp, mm, xiP+-)."""
import sys, time, numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE
SO = H.SO
MOMS = [[1, 2, -1, 1], [2, 0, 1, -1], [0, 1, -2, 1], [1, -1, 1, 2], [-1, 1, 2, 1], [2, 1, 0, 1]]
XI = {'P1': SO.xi_generic('P'), 'M1': SO.xi_generic('M', coef=(2, -1, 1, 0, 1, 1, -1, 2)),
      'P2': SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1)), 'M2': SO.xi_generic('M', coef=(1, 1, 0, -1, 2, 0, 1, 1))}
BOS = [('AV', 'AsV'), ('AV', 'AsW'), ('AW', 'AsV'), ('AW', 'AsW'), ('lamP', 'lamsP'), ('lamP', 'lamsM'), ('lamM', 'lamsP'),
       ('lamM', 'lamsM'), ('c', 'cs'), ('cb', 'cbs'), ('cb', 'AV'), ('cb', 'AW'), ('cbs', 'AsV'), ('cbs', 'AsW')]
FER = [('AV', 'lamsP'), ('AV', 'lamsM'), ('AW', 'lamsP'), ('AW', 'lamsM'), ('lamP', 'AsV'), ('lamP', 'AsW'), ('lamM', 'AsV'),
       ('lamM', 'AsW'), ('cb', 'lamP'), ('cb', 'lamM'), ('cbs', 'lamsP'), ('cbs', 'lamsM')]
SMALL = ('c', 'cb', 'cbs')
NLAM = 3
def npol(sectors):
    out = {}
    for s in sectors:
        if s[0] in SMALL or s[1] in SMALL:
            out[s] = 2
        elif s[0].startswith('lam') or s[1].startswith('lam'):
            out[s] = NLAM
        else:
            out[s] = 3
    return out
B4 = np.array([1, -1, 2, 1])
JOBS = {
    'pm_A': (BOS, lambda L: WE.pair_oddodd(L, XI['P1'], XI['M1']), 11),
    'pm_B': (BOS, lambda L: WE.pair_oddodd(L, XI['P2'], XI['M2']), 12),
    'pp_A': (BOS, lambda L: WE.pair_oddodd(L, XI['P1'], XI['P2']), 13),
    'mm_A': (BOS, lambda L: WE.pair_oddodd(L, XI['M1'], XI['M2']), 14),
    'xPp_A': (FER, lambda L: WE.pair_oddeven(L, XI['P1'], WE.SA.gen_even('P', a=B4.astype(float))), 15),
    'xPm_A': (FER, lambda L: WE.pair_oddeven(L, XI['M1'], WE.SA.gen_even('P', a=B4.astype(float))), 16),
}
if __name__ == '__main__':
    which = sys.argv[1].split(',') if len(sys.argv) > 1 else list(JOBS)
    if len(sys.argv) > 2:
        NLAM = int(sys.argv[2])
    for tag in which:
        secs, fn, seed = JOBS[tag]
        t0 = time.time()
        WE.run_configs(tag, secs, MOMS, npol(secs) if NLAM == 3 else {k: (NLAM if (k[0].startswith('lam') or k[1].startswith('lam')) and not (k[0] in SMALL or k[1] in SMALL) else v) for k, v in npol(secs).items()}, fn, seed)
        print('JOB %s done %.0f s' % (tag, time.time() - t0), flush=True)
