"""Lane W2 session 2, item (b): engine data of the (eta, eta') arity-two equation on two legs in frame Psi (T = infinity).
J = I + c S(eta1) + c' S(eta2) - c c' S^(2)_Psi(eta1, eta2)  (eta1, eta2 odd: commuting ghosts; the sign of G-MME2):
  Ob2 = -(two-letter cycles with S(eta1), S(eta2)) + (cycles with one S^(2)_Psi(eps1(x), eps2(x)) block),
S(eta) = s0(eta) + sum_mu x^mu S(rho(e_mu) eta) (sa_ob.gens_of), eps_i(x) = rho(x) eta_i,
S^(2)_Psi(eps1, eps2) = sum_{mu,nu} x^mu x^nu S^(2)_Psi(rho(e_mu) eta1, rho(e_nu) eta2)  (w2eng.s2_terms incl. the cbar cbar term).
Two position-dependent blocks: injections r1 at the eta1 block (t^1, exact) and r2 at the eta2 block (integers j e_nu, exact
Lagrange interpolation, h = 2: exact to degree 4 in r2); canonical data by the rule of w2cyc (two vertices) and of hk2_tasks2
(one vertex of position degree two).  Values: 5-vectors (1, log2, log3, log5, log7), units u; keys as KP.json
('0', '0b0..3', '0g..') and the poles ('1', '1b..', '1g..')."""
import sys, time, numpy as np
from fractions import Fraction
import hk2 as H
H.activate('new')
import w2eng as WE
import w2cyc as CY
import w2_run_eng1 as R1
import w2_run_eng2 as R2_
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
SS = [np.asarray(m) for m in H.S1.SS]
MI = (Fraction(0), Fraction(-1))
M1 = (Fraction(-1), Fraction(0))
H2 = 2
W = CY.lagrange_d1(H2)


def red(res, w, tt):
    return SO.reduce_colour(res, 2, w, tt).get('(Y0,Y1)', SA.vzero())


def gens_eta(eta, tag):
    eta = np.asarray(eta)
    out = {'0': SA.gen_s0(eta, name='s0' + tag)}
    for m in range(4):
        xm = np.rint((SS[m] @ eta).real).astype(int) + 1j * np.rint((SS[m] @ eta).imag).astype(int)
        out[m] = SA.gen_odd(xm, name='eta%s_%d' % (tag, m))
    return out


def s2_gen(eta1, eta2, r, s):
    T = {}
    pairs = [(r, s)] if r == s else [(r, s), (s, r)]
    for k, (a, b) in enumerate(pairs):
        for nm, val in WE.s2_terms(SS[a] @ np.asarray(eta1), SS[b] @ np.asarray(eta2), True).items():
            T['%s_%d' % (nm, k)] = val
    return SA.gen_from_terms('S2_%d%d' % (r, s), T, 0)


def zero_dens():
    return {'a': SA.vzero(), 'b': [SA.vzero() for _ in range(4)], 'g': {(r, s): SA.vzero() for r in range(4) for s in range(r, 4)}}


def add(acc, key, v, c=None, idx=None):
    v = v if c is None else SA.vscale(v, c)
    if key == 'a':
        acc['a'] = SA.vadd(acc['a'], v)
    elif key == 'b':
        acc['b'][idx] = SA.vadd(acc['b'][idx], v)
    else:
        acc['g'][idx] = SA.vadd(acc['g'][idx], v)


def two_letter(L, g1, g2, w):
    acc = zero_dens()
    names = ['x1', 'x2']
    r = CY.cycle_sum2(L, [g1['0'], g2['0']], slotnames=names, what=(w,))
    add(acc, 'a', red(r, w, 0))
    for mu in range(4):                                   # x^mu at eta1 only
        r = CY.cycle_sum2(CY.legs_shift(L, r1=I4[mu]), [g1[mu], g2['0']], slotnames=names, inj={0: (None, I4[mu])}, what=(w,))
        add(acc, 'a', red(r, w, 1), MI); add(acc, 'b', red(r, w, 0), MI, mu)
    for nu in range(4):                                   # x^nu at eta2 only
        r = CY.cycle_sum2(CY.legs_shift(L, r1=I4[nu]), [g1['0'], g2[nu]], slotnames=names, inj={1: (None, I4[nu])}, what=(w,))
        add(acc, 'a', red(r, w, 1), MI); add(acc, 'b', red(r, w, 0), MI, nu)
    for mu in range(4):
        for nu in range(4):
            gk = (min(mu, nu), max(mu, nu))
            d2 = SA.vzero()
            for j in range(-H2, H2 + 1):
                r0 = (j * I4[nu]).astype(complex)
                r = CY.cycle_sum2(CY.legs_shift(L, r0=r0, r1=I4[mu]), [g1[mu], g2[nu]], slotnames=names,
                                  inj={0: (None, I4[mu]), 1: (r0, None)}, what=(w,))
                if j == 0:
                    add(acc, 'b', red(r, w, 1), M1, nu)          # beta^nu += -d_{r1 mu} V(0)
                    add(acc, 'g', red(r, w, 0), M1, gk)          # gamma^{mu nu} += -V(0)
                if W[j] != 0:
                    d2 = SA.vadd(d2, SA.vscale(red(r, w, 1), (W[j], Fraction(0))))
            add(acc, 'a', d2, M1)                                 # alpha += -d_{r2 nu} d_{r1 mu} V
            r = CY.cycle_sum2(CY.legs_shift(L, r1=I4[nu]), [g1[mu], g2[nu]], slotnames=names, inj={1: (None, I4[nu])}, what=(w,))
            add(acc, 'b', red(r, w, 1), M1, mu)                  # beta^mu += -d_{r2 nu} V(0)
    return acc


def s2_part(L, eta1, eta2, w):
    acc = zero_dens()
    for r_ in range(4):
        for s_ in range(r_, 4):
            G = s2_gen(eta1, eta2, r_, s_)
            res = CY.cycle_sum2(CY.legs_shift(L, r1=I4[r_]), [], s2=G, s2inj=(None, I4[r_]), what=(w,))
            Gr0, Gr1 = red(res, w, 0), red(res, w, 1)
            if r_ == s_:
                Gs1 = Gr1
            else:
                res = CY.cycle_sum2(CY.legs_shift(L, r1=I4[s_]), [], s2=G, s2inj=(None, I4[s_]), what=(w,))
                Gs1 = red(res, w, 1)
            drs = SA.vzero()
            for j in range(-H2, H2 + 1):
                if W[j] == 0:
                    continue
                r0 = (j * I4[s_]).astype(complex)
                res = CY.cycle_sum2(CY.legs_shift(L, r0=r0, r1=I4[r_]), [], s2=G, s2inj=(r0, I4[r_]), what=(w,))
                drs = SA.vadd(drs, SA.vscale(red(res, w, 1), (W[j], Fraction(0))))
            add(acc, 'a', drs, M1)
            if r_ == s_:
                add(acc, 'b', Gr1, (Fraction(-2), Fraction(0)), r_)
            else:
                add(acc, 'b', Gr1, M1, s_); add(acc, 'b', Gs1, M1, r_)
            add(acc, 'g', Gr0, M1, (r_, s_))
    return acc


def pair_etaeta(L, eta1, eta2, what=('fin', ('pole', 1))):
    g1, g2 = gens_eta(eta1, 'a'), gens_eta(eta2, 'b')
    out = {}
    for w, wn in (('fin', '0'), (('pole', 1), '1')):
        A = two_letter(L, g1, g2, w)
        B = s2_part(L, eta1, eta2, w)
        out[wn] = SA.vadd(SA.vscale(A['a'], (-1, 0)), B['a'])
        for mu in range(4):
            out[wn + 'b%d' % mu] = SA.vadd(SA.vscale(A['b'][mu], (-1, 0)), B['b'][mu])
        for (r_, s_) in A['g']:
            out[wn + 'g%d%d' % (r_, s_)] = SA.vadd(SA.vscale(A['g'][(r_, s_)], (-1, 0)), B['g'][(r_, s_)])
        if wn == '0':
            out['0_two_a'] = A['a']; out['0_s2_a'] = B['a']
    return out


ETA = R2_.ETA
SMALL = ('c', 'cb', 'cbs')
def npol(nl, na, ns):
    return {s: (ns if (s[0] in SMALL or s[1] in SMALL) else (nl if s[0].startswith('lam') else na)) for s in R1.BOS}


JOBS = {'ee_PM': (lambda L: pair_etaeta(L, ETA['P1'], ETA['M1']), 61),      # eta+ in S+ (x) W*, eta- in S- (x) W: {S, Sbar} = K
        'ee_PP': (lambda L: pair_etaeta(L, ETA['P1'], SO.eta_generic('P', coef=(2, 1, 0, -1, 1, -2, 1, 1))), 62)}   # {S, S'} = 0
if __name__ == '__main__':
    which = sys.argv[1].split(',')
    nl, na, ns = (int(x) for x in sys.argv[2].split(',')) if len(sys.argv) > 2 else (2, 1, 1)
    for tag in which:
        fn, seed = JOBS[tag]
        t0 = time.time()
        WE.run_configs(tag, R1.BOS, R1.MOMS, npol(nl, na, ns), fn, seed)
        print('JOB %s done %.0f s' % (tag, time.time() - t0), flush=True)
