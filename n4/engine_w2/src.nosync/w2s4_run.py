"""Lane W2 session 4, item (c): engine data of (Delta, eta) and (eta, eta') on two legs in frame Psi, T = infinity, with the
central-difference drivers of w2s4_eng (gate t_w2s4_eng.py), eps^0 and eps^-1 in one pass.
  DE     : x = Delta (even), y = eta = ETA['P1'] in S_+ (x) W^*:  Ob2 = raw (FER sectors)
  EE_PM  : eta_+ = ETA['P1'], eta_- = ETA['M1'] ({S, Sbar} = K_b):  Ob2 = -(two-letter) + (S^(2)_Psi block) (BOS sectors)
  EE_PP  : eta_+ = ETA['P1'], eta_+' = eta_generic('P', (2,1,0,-1,1,-2,1,1)) ({S, S'} = 0)
Parallel / resumable: python3 w2s4_run.py <job> <part> <nparts> [nl,na,ns]  ->  out.nosync/w2/<job>_p<part>of<nparts>.json"""
import sys, time
import numpy as np
import hk2 as H
H.activate('new')
import w2s4_eng as S4, w2_run_eng1 as R1, w2_run_eng2 as R2_
SO = H.SO
ETA = R2_.ETA
ETAP2 = SO.eta_generic('P', coef=(2, 1, 0, -1, 1, -2, 1, 1))
SMALL = ('c', 'cb', 'cbs')


def npol_of(sectors, nl, na, ns):
    return {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if 'lam' in s[0] + s[1] else na)) for s in sectors}


JOBS = {'DE': (R1.FER, lambda L: S4.pair_DE(L, ETA['P1']), 91, (4, 2, 1)),
        'EE_PM': (R1.BOS, lambda L: S4.pair_EE(L, ETA['P1'], ETA['M1']), 92, (7, 2, 1)),
        'EE_PP': (R1.BOS, lambda L: S4.pair_EE(L, ETA['P1'], ETAP2), 93, (7, 2, 1))}      # session 5: engine run with (7,2,1) (the (5,2,1) set is short, as for EE_PM)

if __name__ == '__main__':
    job = sys.argv[1]; part = int(sys.argv[2]); nparts = int(sys.argv[3])
    secs, fn, seed, npl = JOBS[job]
    if len(sys.argv) > 4:
        npl = tuple(int(x) for x in sys.argv[4].split(','))
    t0 = time.time()
    S4.run_part(job, secs, R1.MOMS, npol_of(secs, *npl), fn, seed, part, nparts)
    print('JOB %s part %d/%d done %.0f s' % (job, part, nparts, time.time() - t0), flush=True)
