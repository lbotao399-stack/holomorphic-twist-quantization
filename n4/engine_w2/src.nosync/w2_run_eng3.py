"""Lane W2 engine data, step 3: (xi, eta) on two legs in frame Psi, position degree <= 1.
Ob2(xi,eta) = -(two-letter cycles with S(xi), S(eta)) + (cycles with one S^(2)_Psi(xi, rho(x) eta) block), canonical data
alpha, beta^mu (S(eta) = s0 + sum_mu x^mu S(rho(e_mu) eta) and S^(2)(xi, rho(x)eta) = sum_mu x^mu S^(2)(xi, rho(e_mu)eta) by
momentum injection, sa_ob.density rule)."""
import sys, time, numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE
import w2_run_eng1 as R1
import w2_run_eng2 as R2_
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
SS = [np.asarray(m) for m in H.S1.SS]


def pair_xieta(L, xi, eta, what=('fin', ('pole', 1))):
    d = SO.density({'kind': 'eta', 'eta': eta}, L, other={'kind': 'xi', 'xi': xi}, what=what)
    out = {}
    for w, wn in (('fin', '0'), (('pole', 1), '1')):
        a2 = d[w]['alpha'].get('(Y0,Y1)', SA.vzero())
        b2 = [d[w]['beta'][mu].get('(Y0,Y1)', SA.vzero()) for mu in range(4)]
        a1 = SA.vzero(); b1 = [SA.vzero() for _ in range(4)]
        for mu in range(4):
            L2 = SO._shift_last(L, mu)
            r = SA.cycle_sum(L2, [], s2=WE.gen_s2(xi, SS[mu] @ eta), r1=I4[mu], what=(w,))
            g1 = SO.reduce_colour(r, 2, w, 1).get('(Y0,Y1)', SA.vzero())
            g0 = SO.reduce_colour(r, 2, w, 0).get('(Y0,Y1)', SA.vzero())
            a1 = SA.vadd(a1, SA.vscale(g1, SO.MINUS_I))
            b1[mu] = SA.vscale(g0, SO.MINUS_I)
        out[wn] = SA.vadd(SA.vscale(a2, (-1, 0)), a1)
        for mu in range(4):
            out[wn + 'b%d' % mu] = SA.vadd(SA.vscale(b2[mu], (-1, 0)), b1[mu])
        out[wn + '_two'] = a2
        out[wn + '_s2'] = a1
    return out


XI, ETA = R1.XI, R2_.ETA
ETA2 = SO.eta_generic('P', coef=(2, 1, 0, -1, 1, -2, 1, 1))
SMALL = ('c', 'cb', 'cbs')
def npol(nl, na, ns):
    out = {}
    for s in R1.BOS:
        out[s] = ns if (s[0] in SMALL or s[1] in SMALL) else (nl if s[0].startswith('lam') else na)
    return out
JOBS = {'xe_PP': (lambda L: pair_xieta(L, XI['P1'], ETA['P1']), 31),       # xi in S+ (x) W, eta in S+ (x) W*  ([xi,eta] != 0)
        'xe_PM': (lambda L: pair_xieta(L, XI['P1'], ETA['M1']), 32),       # eta in S- (x) W  ([xi,eta] = 0)
        'xe_PP2': (lambda L: pair_xieta(L, XI['P2'], ETA2), 33)}           # second parameter point
if __name__ == '__main__':
    which = sys.argv[1].split(',')
    nl, na, ns = (int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 else (6, 2, 1)
    for tag in which:
        fn, seed = JOBS[tag]
        t0 = time.time()
        WE.run_configs(tag, R1.BOS, R1.MOMS, npol(nl, na, ns), fn, seed)
        print('JOB %s done %.0f s' % (tag, time.time() - t0), flush=True)
