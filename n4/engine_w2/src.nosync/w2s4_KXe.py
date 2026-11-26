"""Lane W2 session 4, item (a): extra engine configurations of (K_b, xi) for the saturation of the psi block (the KX run of
w2s3_KX.py is short by 32 rows: S4_KX_sat.json; any six extra configurations per sector of one sector group saturate it,
t_w2s4_KXsat2.json).  Same pair and data convention as w2s3_KX.py (b = (1,-1,2,1), xi = XI['P1'], Ob2 = raw), with the
central-difference stencil for the quadratic Taylor blocks of K_b (exact: the values are polynomials of degree <= 2 in the
injection, gate below against w2_run_eng5.KP_density, five-point and nine-point stencils).
usage: python3 w2s4_KXe.py gate | run <part> <nparts>"""
import os, sys, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE, w2s4_eng as S4, w2_run_eng1 as R1, w2_run_eng5 as R5, hk2_tasks2 as T2
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
XI = np.asarray(R1.XI['P1'])
HALF = (Fraction(1, 2), Fraction(0)); MHALF = (Fraction(-1, 2), Fraction(0))
SECTORS = [('cb', 'lamP'), ('cb', 'lamM'), ('cbs', 'lamsP'), ('cbs', 'lamsM')]
SEED = 85


def _cyc2(L, gen, GP, r0=None, r1=None):
    res = SA.cycle_sum(L, [gen, GP], slotnames=['K', 'P'], r0=None if r0 is None else np.asarray(r0, dtype=complex), r1=r1,
                       what=('fin',))
    return SO.reduce_colour(res, 2, 'fin', 0).get('(Y0,Y1)', SA.vzero()), SO.reduce_colour(res, 2, 'fin', 1).get('(Y0,Y1)', SA.vzero())


def kx_density_c(L, b=R5.BK, GP=None, quad=True, rest=True):
    """= w2_run_eng5.KP_density with the second generator GP, central differences in the numeric injection"""
    g = T2.gens_K(b)
    V0 = SA.vzero
    alpha = V0(); beta = [V0() for _ in range(4)]; gamma = [[V0() for _ in range(4)] for _ in range(4)]
    MI, M1 = T2.MI, T2.M1
    if 'sK' in g and rest:
        a0, _ = _cyc2(L, g['sK'], GP)
        alpha = SA.vadd(alpha, a0)
    for r, gen in (g['lin'].items() if rest else []):
        G0, G1 = _cyc2(T2._legs_shift(L, r1=I4[r]), gen, GP, r1=I4[r])
        alpha = SA.vadd(alpha, SA.vscale(G1, MI)); beta[r] = SA.vadd(beta[r], SA.vscale(G0, MI))
    for (r, s), gen in (g['quad'].items() if quad else []):
        vals = {}
        for j in (-1, 0, 1):
            rj = (j * I4[s]).astype(complex)
            vals[j] = _cyc2(T2._legs_shift(L, r0=rj, r1=I4[r]), gen, GP, r0=rj, r1=I4[r])
        Gr0, Gr1 = vals[0]
        drs = SA.vadd(SA.vscale(vals[1][1], HALF), SA.vscale(vals[-1][1], MHALF))          # d_s d_r V
        alpha = SA.vadd(alpha, SA.vscale(drs, M1))
        if r == s:
            beta[r] = SA.vadd(beta[r], SA.vscale(Gr1, (-2, 0))); gamma[r][r] = SA.vadd(gamma[r][r], SA.vscale(Gr0, M1))
        else:
            Gs1 = SA.vadd(SA.vscale(vals[1][0], HALF), SA.vscale(vals[-1][0], MHALF))       # d_s V(0)
            beta[s] = SA.vadd(beta[s], SA.vscale(Gr1, M1)); beta[r] = SA.vadd(beta[r], SA.vscale(Gs1, M1))
            gamma[r][s] = SA.vadd(gamma[r][s], SA.vscale(Gr0, M1))
    out = {'0': alpha}
    for mu in range(4):
        out['0b%d' % mu] = beta[mu]
    for r in range(4):
        for s in range(r, 4):
            out['0g%d%d' % (r, s)] = gamma[r][s] if r == s else SA.vadd(gamma[r][s], gamma[s][r])
    return out


def gp():
    return SA.gen_odd(XI, name='xiKX')


if __name__ == '__main__':
    if sys.argv[1] == 'gate':
        R5.GP = gp()
        R = WE.Rng(3)
        out = {}
        for (t1, t2) in [('cb', 'lamP'), ('AV', 'lamsP')]:
            p = np.asarray(R1.MOMS[2])
            L = [WE.leg(t1, R.pol(t1), p), WE.leg(t2, R.pol(t2), -p)]
            t0 = time.time(); a = kx_density_c(L, GP=R5.GP); ta = time.time() - t0
            t0 = time.time(); b = R5.KP_density(L, b=R5.BK); tb = time.time() - t0
            d = max(abs(x[0] - y[0]) + abs(x[1] - y[1]) for k in a for x, y in zip(a[k], b[k]))
            v = max(abs(x[0]) + abs(x[1]) for k in a for x in a[k])
            out['%s|%s' % (t1, t2)] = {'max |central - nine-point|': float(d), 'max |value|': float(v), 'seconds central': round(ta, 1),
                                        'seconds nine-point': round(tb, 1)}
            print(out, flush=True)
        out['pass'] = all(x['max |central - nine-point|'] == 0 for x in out.values() if isinstance(x, dict)) and max(x['max |value|'] for x in out.values() if isinstance(x, dict)) > 0
        json.dump(out, open(os.path.join(WE.OUT, 't_w2s4_KXe.json'), 'w'), indent=1)
        print(json.dumps(out, indent=1))
    else:
        part, nparts = int(sys.argv[2]), int(sys.argv[3])
        G = gp()
        S4.run_part('KXe', SECTORS, R1.MOMS, {s: 2 for s in SECTORS}, lambda L: kx_density_c(L, GP=G), SEED, part, nparts)
        print('JOB KXe part %d/%d done' % (part, nparts), flush=True)
