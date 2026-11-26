"""Lane W2 session 3, item (b): engine data of the pair (K_b, xi) on two legs in frame Psi, T = infinity.
x = K_b (even, position degree <= 2: Taylor blocks of v and s_{K_b}Psi, hk2_tasks2.gens_K), y = xi (odd, constant):
Ob2(K_b, xi) = (-1)^{|K|} [c^xi c^K] = raw (w2_run_eng5.KP_density with the second generator xi).
Canonical data alpha, beta^mu, gamma^{rs} (keys '0', '0b0..3', '0g..'), units u, 5-vectors (1, log2, log3, log5, log7).
Tree bracket (w2s3_KXa.py): S([K,xi]) = -{S(K),S(xi)} = S(eta_z)  ([K,Q] = S).
usage: python3 w2s3_KX.py [nlam,na,ns]"""
import sys, time
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE
import w2_run_eng1 as R1
import w2_run_eng5 as R5
SA = H.SA
XI = R1.XI['P1']

if __name__ == '__main__':
    R5.GP = SA.gen_odd(np.asarray(XI), name='xiKX')
    nl, na, ns = (int(x) for x in sys.argv[1].split(',')) if len(sys.argv) > 1 else (4, 2, 1)
    SMALL = ('c', 'cb', 'cbs')
    npol = {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if 'lam' in s[0] + s[1] else na)) for s in R1.FER}
    t0 = time.time()
    WE.run_configs('KX', R1.FER, R1.MOMS, npol, lambda L: R5.KP_density(L, b=R5.BK), 81)
    print('JOB KX done %.0f s' % (time.time() - t0), flush=True)
