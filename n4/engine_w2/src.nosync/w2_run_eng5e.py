"""Lane W2 session 2, item (a): (K_b, P_b') engine data at the common W1 comparison point b = b' = e_0 ((b,b') = 1, M_{b^b'} = 0);
same density as w2_run_eng5.KP_density (Taylor blocks of v(y) = (y,y) e_0 - 2 y_0 y, cbar terms, s_{K}Psi; P_{e_0} constant).
usage: python3 w2_run_eng5e.py nl,na,ns   -> out.nosync/w2/KP_e0.json"""
import sys, time, numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE
import w2_run_eng1 as R1
import w2_run_eng5 as R5
SA = H.SA
E0 = np.array([1, 0, 0, 0])
if __name__ == '__main__':
    R5.GP = SA.gen_even('Pprime', a=E0.astype(float))
    nl, na, ns = (int(x) for x in sys.argv[1].split(',')) if len(sys.argv) > 1 else (2, 1, 1)
    npol = {s: (ns if (s[0] in R5.SMALL or s[1] in R5.SMALL) else (nl if s[0].startswith('lam') else na)) for s in R1.BOS}
    t0 = time.time()
    WE.run_configs('KP_e0', R1.BOS, R1.MOMS, npol, lambda L: R5.KP_density(L, b=E0), 52)
    print('JOB KP_e0 done %.0f s' % (time.time() - t0), flush=True)
