"""Lane W2 engine data, step 5: (K_b, P_b') arity two on two legs in frame Psi, T = infinity (position degree <= 2 from
K_b: Taylor blocks of v(y) = (y,y)b - 2(b,y)y and s_{K_b}Psi at gens[0], P_b' constant at gens[1]); theory = (-1)^{|K|} x
coefficient of theta.. c^P c^K = raw (sa_core rule)."""
import sys, time, numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE
import hk2_tasks2 as T2
import w2_run_eng1 as R1
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
BK = np.array([1, -1, 2, 1]); BP = np.array([1, 0, 1, -1])
GP = None


def _cyc2(L, gen, r0=None, r1=None, w='fin'):
    res = SA.cycle_sum(L, [gen, GP], slotnames=['K', 'P'], r0=None if r0 is None else np.asarray(r0, dtype=complex), r1=r1,
                       what=(w,))
    return SO.reduce_colour(res, 2, w, 0).get('(Y0,Y1)', SA.vzero()), SO.reduce_colour(res, 2, w, 1).get('(Y0,Y1)', SA.vzero())


def KP_density(L, b=BK, w='fin', dmax=6):
    g = T2.gens_K(b)
    V0 = SA.vzero
    alpha = V0(); beta = [V0() for _ in range(4)]; gamma = [[V0() for _ in range(4)] for _ in range(4)]
    MI, M1 = T2.MI, T2.M1
    if 'sK' in g:
        a0, _ = _cyc2(L, g['sK'], w=w)
        alpha = SA.vadd(alpha, a0)
    for r, gen in g['lin'].items():
        G0, G1 = _cyc2(T2._legs_shift(L, r1=I4[r]), gen, r1=I4[r], w=w)
        alpha = SA.vadd(alpha, SA.vscale(G1, MI)); beta[r] = SA.vadd(beta[r], SA.vscale(G0, MI))
    W = T2._lagrange_d((dmax + 2) // 2)
    for (r, s), gen in g['quad'].items():
        Gr0, Gr1 = _cyc2(T2._legs_shift(L, r1=I4[r]), gen, r1=I4[r], w=w)
        Gs1 = Gr1 if r == s else _cyc2(T2._legs_shift(L, r1=I4[s]), gen, r1=I4[s], w=w)[1]
        drs = V0()
        for j, cj in W.items():
            if cj == 0:
                continue
            rj = (j * I4[s]).astype(complex)
            _, t1 = _cyc2(T2._legs_shift(L, r0=rj, r1=I4[r]), gen, r0=rj, r1=I4[r], w=w)
            drs = SA.vadd(drs, SA.vscale(t1, (cj, 0)))
        alpha = SA.vadd(alpha, SA.vscale(drs, M1))
        if r == s:
            beta[r] = SA.vadd(beta[r], SA.vscale(Gr1, (-2, 0))); gamma[r][r] = SA.vadd(gamma[r][r], SA.vscale(Gr0, M1))
        else:
            beta[s] = SA.vadd(beta[s], SA.vscale(Gr1, M1)); beta[r] = SA.vadd(beta[r], SA.vscale(Gs1, M1))
            gamma[r][s] = SA.vadd(gamma[r][s], SA.vscale(Gr0, M1))
    out = {'0': alpha}
    for mu in range(4):
        out['0b%d' % mu] = beta[mu]
    for r in range(4):
        for s in range(r, 4):
            out['0g%d%d' % (r, s)] = gamma[r][s] if r == s else SA.vadd(gamma[r][s], gamma[s][r])
    return out


SMALL = ('c', 'cb', 'cbs')
if __name__ == '__main__':
    GP = SA.gen_even('Pprime', a=BP.astype(float))
    nl, na, ns = (int(x) for x in sys.argv[1].split(',')) if len(sys.argv) > 1 else (5, 2, 1)
    npol = {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if s[0].startswith('lam') else na)) for s in R1.BOS}
    t0 = time.time()
    WE.run_configs('KP', R1.BOS, R1.MOMS, npol, KP_density, 51)
    print('JOB KP done %.0f s' % (time.time() - t0), flush=True)
