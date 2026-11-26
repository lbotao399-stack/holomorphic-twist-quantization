"""Lane W2 engine data, step 4: arity one along K_b on two legs in frame Psi (position degree <= 2; hk2_tasks2.K_density:
Taylor blocks of v(y) = (y,y)b - 2(b,y)y with their cbar terms and s_{K_b}Psi = 4 int (cbar, iota_b A|_V))."""
import sys, time, numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE
import hk2_tasks2 as T2
import w2_run_eng1 as R1
SA = H.SA
BK = np.array([1, -1, 2, 1])
SECK = [('AV', 'AV'), ('AW', 'AW'), ('lamP', 'lamM'), ('c', 'AsV'), ('c', 'cb'), ('lamP', 'lamP'), ('AV', 'AW'), ('c', 'AsW')]


def obK(L, b=BK):
    al, be, ga = T2.K_density(L, b)
    out = {'0': al}
    for mu in range(4):
        out['0b%d' % mu] = be[mu]
    for r in range(4):
        for s in range(r, 4):
            g = ga[r][s] if r == s else SA.vadd(ga[r][s], ga[s][r])
            out['0g%d%d' % (r, s)] = g
    return out


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    t0 = time.time()
    WE.run_configs('ob1K', SECK, R1.MOMS[:3], {'default': n}, obK, 41)
    print('JOB ob1K done %.0f s' % (time.time() - t0), flush=True)
