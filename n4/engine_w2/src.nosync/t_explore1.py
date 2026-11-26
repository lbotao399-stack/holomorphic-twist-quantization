import sys, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
import hk2 as H
H.activate('new')
import hk2mode as HM
SA, SO, SF = H.SA, H.SO, H.SF
V0 = SA.vzero
rng = np.random.default_rng(5)
def rp():
    while True:
        p = rng.integers(-2, 3, size=4)
        if p @ p and not (p == 0).sum() > 2:
            return p
for spec in ({'kind': 'none'}, {'kind': 'Delta'}, {'kind': 'P', 'b': np.array([1, -1, 2, 1])}):
    for t1, t2 in (('c', 'cb'), ('cb', 'c')):
        for _ in range(2):
            p = rp()
            L = [SA.leg(t1, np.array([1], complex), p), SA.leg(t2, np.array([1], complex), -p)]
            if spec['kind'] == 'none':
                r = SA.cycle_sum(L, [], what=('fin', ('pole', 1)))
                a = SO.reduce_colour(r, 2, 'fin', 0).get('(Y0,Y1)', V0())
                rl = SA.cycle_sum(L, [], what=('log',))
                lg = SO.reduce_colour(rl, 2, 'log', 0).get('(Y0,Y1)', V0())
                print('arity0', t1, t2, 'p2=%d' % (p @ p), 'fin', SF.vstr(a), 'log', SF.vstr(lg))
            else:
                d = SO.density(spec, L, what=('fin',))
                a = d['fin']['alpha'].get('(Y0,Y1)', V0())
                bz = all(SA.viszero(d['fin']['beta'][m].get('(Y0,Y1)', V0())) for m in range(4))
                print(spec['kind'], t1, t2, 'p2=%d' % (p @ p), 'alpha', SF.vstr(a), 'beta0', bz)
