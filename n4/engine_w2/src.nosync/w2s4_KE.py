"""Lane W2 session 4, item (b): engine data of the pair (K_b, eta) on two legs in frame Psi, T = infinity, canonical data up to
position degree THREE (alpha, beta^mu, gamma^{rs}, delta^{rst}: 35 components), eps^0 and eps^-1.

x = K_b (even; blocks sK (degree 0), lin_r (y^r), quad_rs (y^r y^s), hk2_tasks2.gens_K), y = eta (odd; blocks s0, eta_mu = S(rho_mu eta)
(y^mu), w2_run_eng6.gens_eta).  Ob2(K_b, eta) = (-1)^{|K|} [theta.. c^eta c^K] = raw (slots K, eta).
Canonical rule (position monomial x^m, |m| = k, carried by the blocks; V the cycle value with the injections r1 at the K block and r2 at
the eta block, last leg at -p - r1 - r2):  component(m minus S) += (-i)^k d^S V(0)  for every subset S of the positions of m, the
derivative of each position taken in the injection of its own block.  (Leibniz: int x^m w = w(r) (i d_r)^m delta(r) and
d_r = -d_K, K = -r the total momentum; reproduces the rules of w2dens / w2cyc for k <= 2.)
Exactness: at eps^0 and eps^-1 every value is a homogeneous polynomial of degree n_d <= 2 in all momenta (block weights 1 + 1/2,
FER sectors), so first derivatives by central differences, the mixed (r1_s, r2_mu) derivative by one extra point, and d^3 V = 0.
Gate (t_w2s4_KE.py): the pieces of degree <= 2 equal w2s4_eng.two_letter_c / w2s4_KXe.kx_density_c; the t^1 part is linear in
the numeric injections (one extra point per block pair on the gate configuration).
usage: python3 w2s4_KE.py run <part> <nparts> [nl,na,ns]"""
import os, sys, json, time, itertools
from fractions import Fraction
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE, w2cyc as CY, w2s4_eng as S4, w2_run_eng6 as E6, hk2_tasks2 as T2, w2_run_eng1 as R1
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
WHAT = ('fin', ('pole', 1))
WN = {'fin': '0', ('pole', 1): '1'}
MONOS2 = [(m, n) for m in range(4) for n in range(m, 4)]
MONOS3 = [(r, s, t) for r in range(4) for s in range(r, 4) for t in range(s, 4)]
BK0 = np.array([1, 0, 0, 0])
F = Fraction


def key_of(rest):
    rest = tuple(sorted(rest))
    if len(rest) == 0:
        return ''
    if len(rest) == 1:
        return 'b%d' % rest[0]
    if len(rest) == 2:
        return 'g%d%d' % rest
    return 'd%d%d%d' % rest


def zacc():
    return {w: {} for w in WHAT}


def add(acc, w, comp, v, c):
    """acc[w][comp] += c v, c complex (Fraction pair)"""
    d = acc[w]
    d[comp] = SA.vadd(d.get(comp, SA.vzero()), SA.vscale(v, c))


def cz(z):
    """complex number (multiple of i^k times a rational) -> Fraction pair"""
    return (F(z.real).limit_denominator(64), F(z.imag).limit_denominator(64))


def red(res, w, tt):
    return SO.reduce_colour(res, 2, w, tt).get('(Y0,Y1)', SA.vzero())


def cyc(L, gK, gE, injK=None, injE=None):
    """cycle sum with one K block and one eta block; injK/injE = (r0 numeric, r1 direction of the exact t) or None"""
    inj = {}
    rtot0 = np.zeros(4, dtype=complex); rtot1 = np.zeros(4, dtype=int)
    if injK is not None:
        inj[0] = injK
        if injK[0] is not None:
            rtot0 = rtot0 + np.asarray(injK[0], dtype=complex)
        if injK[1] is not None:
            rtot1 = rtot1 + np.asarray(injK[1], dtype=int)
    if injE is not None:
        inj[1] = injE
        if injE[0] is not None:
            rtot0 = rtot0 + np.asarray(injE[0], dtype=complex)
        if injE[1] is not None:
            rtot1 = rtot1 + np.asarray(injE[1], dtype=int)
    Ls = CY.legs_shift(L, r0=rtot0 if np.any(rtot0) else None, r1=rtot1 if np.any(rtot1) else None)
    r = CY.cycle_sum2(Ls, [gK, gE], slotnames=['K', 'eta'], inj=inj or None, what=WHAT)
    return {w: (red(r, w, 0), red(r, w, 1)) for w in WHAT}


def half_diff(a, b):
    return SA.vadd(SA.vscale(a, (F(1, 2), F(0))), SA.vscale(b, (F(-1, 2), F(0))))


def ke_density(L, b, eta, check_lin=False, parts=('a', 'q0', 'qe')):
    """parts: 'a' = (sK, s0), (sK, eta_mu), (lin_r, s0), (lin_r, eta_mu); 'q0' = (quad_rs, s0); 'qe' = (quad_rs, eta_mu)"""
    gK = T2.gens_K(b)
    gE = E6.gens_eta(eta, 'b')
    acc = zacc()
    MI = (F(0), F(-1)); M1 = (F(-1), F(0)); PI = (F(0), F(1))
    lin_checks = []
    # degree 0 / 1 pieces
    if 'sK' in gK and 'a' in parts:
        v = cyc(L, gK['sK'], gE['0'])
        for w in WHAT:
            add(acc, w, '', v[w][0], (F(1), F(0)))
        for mu in [m for m in range(4) if m in gE]:
            v = cyc(L, gK['sK'], gE[mu], injE=(None, I4[mu]))
            for w in WHAT:
                add(acc, w, '', v[w][1], MI); add(acc, w, 'b%d' % mu, v[w][0], MI)
    for r_, gen in (gK['lin'].items() if 'a' in parts else []):
        v = cyc(L, gen, gE['0'], injK=(None, I4[r_]))
        for w in WHAT:
            add(acc, w, '', v[w][1], MI); add(acc, w, 'b%d' % r_, v[w][0], MI)
        # (lin_r, eta_mu): x^r (K) x^mu (eta), factor (-i)^2 = -1
        for mu in [m for m in range(4) if m in gE]:
            vals = {j: cyc(L, gen, gE[mu], injK=(None, I4[r_]), injE=(None if j == 0 else (j * I4[mu]).astype(complex), None))
                    for j in (-1, 0, 1)}
            for w in WHAT:
                V0, T0 = vals[0][w]
                add(acc, w, key_of((r_, mu)), V0, M1)                                           # S = {}
                add(acc, w, key_of((mu,)), T0, M1)                                              # S = {r}
                add(acc, w, key_of((r_,)), half_diff(vals[1][w][0], vals[-1][w][0]), M1)       # S = {mu}
                add(acc, w, '', half_diff(vals[1][w][1], vals[-1][w][1]), M1)                  # S = {r, mu}
    # quadratic K blocks
    for (r_, s_), gen in gK['quad'].items():
        # (quad_rs, s0): x^r x^s at the K block (r1 = t e_r + j e_s)
        vals = {} if 'q0' not in parts else {j: cyc(L, gen, gE['0'], injK=(None if j == 0 else (j * I4[s_]).astype(complex), I4[r_])) for j in (-1, 0, 1)}
        for w in (WHAT if vals else ()):
            V0, T0 = vals[0][w]
            dS = half_diff(vals[1][w][0], vals[-1][w][0]); dRS = half_diff(vals[1][w][1], vals[-1][w][1])
            add(acc, w, key_of((r_, s_)), V0, M1)
            add(acc, w, key_of((s_,)), T0, M1)                                                  # S = {r}
            add(acc, w, key_of((r_,)), dS if r_ != s_ else T0, M1)                              # S = {s}
            add(acc, w, '', dRS, M1)                                                            # S = {r, s}
        # (quad_rs, eta_mu): x^r x^s (K) x^mu (eta), factor (-i)^3 = i
        for mu in ([m for m in range(4) if m in gE] if 'qe' in parts else []):
            pts = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1)]
            vals = {}
            for (j, jp) in pts:
                injK = (None if j == 0 else (j * I4[s_]).astype(complex), I4[r_])
                injE = (None if jp == 0 else (jp * I4[mu]).astype(complex), None)
                vals[(j, jp)] = cyc(L, gen, gE[mu], injK=injK, injE=injE)
            if check_lin:
                v11 = vals[(1, 1)]
                for w in WHAT:
                    T00 = vals[(0, 0)][w][1]
                    pred = SA.vadd(SA.vadd(T00, half_diff(vals[(1, 0)][w][1], vals[(-1, 0)][w][1])),
                                   half_diff(vals[(0, 1)][w][1], vals[(0, -1)][w][1]))
                    lin_checks.append(max(abs(a[0] - b_[0]) + abs(a[1] - b_[1]) for a, b_ in zip(v11[w][1], pred)))
            for w in WHAT:
                V = {k: vals[k][w][0] for k in vals}; T = {k: vals[k][w][1] for k in vals}
                a_ = half_diff(V[(1, 0)], V[(-1, 0)]); b_ = half_diff(V[(0, 1)], V[(0, -1)])
                c_ = SA.vadd(SA.vscale(SA.vadd(V[(1, 0)], V[(-1, 0)]), (F(1, 2), F(0))), SA.vscale(V[(0, 0)], M1))
                d_ = SA.vadd(SA.vscale(SA.vadd(V[(0, 1)], V[(0, -1)]), (F(1, 2), F(0))), SA.vscale(V[(0, 0)], M1))
                e_ = V[(1, 1)]
                for xx in (V[(0, 0)], a_, b_, c_, d_):
                    e_ = SA.vadd(e_, SA.vscale(xx, M1))
                dr = T[(0, 0)]                                         # d_{r1 r} V
                ds = a_ if r_ != s_ else T[(0, 0)]                     # d_{r1 s} V
                dm = b_                                                # d_{r2 mu} V
                drs = half_diff(T[(1, 0)], T[(-1, 0)])                 # d_{r1 r} d_{r1 s} V
                drm = half_diff(T[(0, 1)], T[(0, -1)])                 # d_{r1 r} d_{r2 mu} V
                dsm = e_ if r_ != s_ else drm                          # d_{r1 s} d_{r2 mu} V
                pos = [r_, s_, mu]
                der = {(): V[(0, 0)], (0,): dr, (1,): ds, (2,): dm, (0, 1): drs, (0, 2): drm, (1, 2): dsm}
                for S in itertools.product((0, 1), repeat=3):
                    if all(S):
                        continue                                       # d^3 V = 0 (degree <= 2)
                    idx = tuple(i for i in range(3) if S[i])
                    rest = tuple(pos[i] for i in range(3) if not S[i])
                    add(acc, w, key_of(rest), der[idx], PI)
    out = {}
    for w in WHAT:
        for comp, v in acc[w].items():
            out[WN[w] + comp] = v
    for w in WHAT:
        for comp in [''] + ['b%d' % m for m in range(4)] + ['g%d%d' % k for k in MONOS2] + ['d%d%d%d' % k for k in MONOS3]:
            out.setdefault(WN[w] + comp, SA.vzero())
    if check_lin:
        out['_lin_check_max'] = [[str(max(lin_checks)), '0']] + [['0', '0']] * 4
    return out


def eta_w():
    return np.load(os.path.join(WE.OUT, 'eta_w.npy'))


SMALL = ('c', 'cb', 'cbs')
if __name__ == '__main__':
    if sys.argv[1] == 'run':
        part, nparts = int(sys.argv[2]), int(sys.argv[3])
        nl, na, ns = (int(x) for x in sys.argv[4].split(',')) if len(sys.argv) > 4 else (1, 1, 1)
        npol = {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if 'lam' in s[0] + s[1] else na)) for s in R1.FER}
        ETA = eta_w()
        S4.run_part('KE', R1.FER, R1.MOMS, npol, lambda L: ke_density(L, BK0, ETA), 95, part, nparts)
        print('JOB KE part %d/%d done' % (part, nparts), flush=True)
