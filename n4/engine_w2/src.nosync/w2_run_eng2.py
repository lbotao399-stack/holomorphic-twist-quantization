"""Lane W2 engine data, step 2: arity one along xi and eta on two legs (frame Psi; and the former gauge fixing for the
pullback comparison: python3 w2_run_eng2.py old ...)."""
import sys, time, numpy as np
import hk2 as H
MODE = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] in ('new', 'old') else 'new'
H.activate(MODE)
import w2eng as WE
import hk2fit as HF
import w2_run_eng1 as R1
SO = H.SO
XI = R1.XI
ETA = {'P1': SO.eta_generic('P'), 'M1': SO.eta_generic('M', coef=(2, 1, -1, 1, 0, 1, 1, -2))}
DEG0 = [('AV', 'lamP'), ('AV', 'lamM'), ('AW', 'lamP'), ('AW', 'lamM'), ('c', 'lamsP'), ('c', 'lamsM'), ('cbs', 'lamP'),
        ('cbs', 'lamM'), ('cb', 'c')]
MOMS = R1.MOMS[:3]


def ob1(spec):
    def fn(L):
        d = SO.density(spec, L, what=('fin', ('pole', 1)))
        out = {}
        for w, wn in (('fin', '0'), (('pole', 1), '1')):
            out[wn] = d[w]['alpha'].get('(Y0,Y1)', SA.vzero())
            for mu in range(4):
                out[wn + 'b%d' % mu] = d[w]['beta'][mu].get('(Y0,Y1)', SA.vzero())
        return out
    return fn


SA = H.SA
JOBS = {'ob1xiP': (DEG0, ob1({'kind': 'xi', 'xi': XI['P1']}), 21), 'ob1xiM': (DEG0, ob1({'kind': 'xi', 'xi': XI['M1']}), 22),
        'ob1etaP': (DEG0, ob1({'kind': 'eta', 'eta': ETA['P1']}), 23), 'ob1etaM': (DEG0, ob1({'kind': 'eta', 'eta': ETA['M1']}), 24)}
if __name__ == '__main__':
    which = [a for a in sys.argv[1:] if a not in ('new', 'old')]
    which = which[0].split(',') if which else list(JOBS)
    for tag in which:
        secs, fn, seed = JOBS[tag]
        t0 = time.time()
        WE.run_configs(tag + ('' if MODE == 'new' else '_old'), secs, MOMS, {'default': 2}, fn, seed)
        print('JOB %s (%s) done %.0f s' % (tag, MODE, time.time() - t0), flush=True)
