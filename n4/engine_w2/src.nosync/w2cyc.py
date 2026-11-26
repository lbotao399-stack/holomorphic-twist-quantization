"""Lane W2 session 2: defect-cycle sums with momentum injection at SEVERAL generator blocks (sa_core.cycle_sum allows one).

cycle_sum2(legs, gens, inj={g: (r0, r1)}, s2=None, s2inj=(r0, r1)): as sa_core.cycle_sum (same enumeration, blocks, signs,
colour words, simplex evaluation), with the injected momentum r0 + t r1 at the S block (or T5 block) of every generator g in inj
and at the S^(2) block; the last leg must absorb the total injection (caller: legs_shift).  t is first order (at most one
generator may carry r1 != 0).
Canonical density of a pair of position-degree-one generators (vertex 1: x^mu, vertex 2: x^nu, injections r1, r2, last leg
eliminated; value of the localized functional = alpha delta + beta^rho d_rho delta + gamma^{rho sigma} d_rho d_sigma delta):
    x^mu (1) x^nu (2):  alpha += -d_{r1 mu} d_{r2 nu} V,  beta^nu += -d_{r1 mu} V,  beta^mu += -d_{r2 nu} V,  gamma^{mu nu} += -V,
    x^mu (1) only:      alpha += -i d_{r1 mu} V,  beta^mu += -i V;     x^nu (2) only: the same with r2,
(V and derivatives at r1 = r2 = 0; d_{r1} by the exact t^1 coefficient, d_{r2} by exact Lagrange interpolation in integer
multiples of e_nu)."""
import itertools, time
from fractions import Fraction
import numpy as np
import hk2 as H
SA, SO = H.SA, H.SO
Z4 = np.zeros(4, dtype=complex)
Z4i = np.zeros(4, dtype=int)
I4 = np.eye(4, dtype=int)


def _inj(inj, g):
    if inj is None or g not in inj:
        return None, None
    return inj[g]


def cycle_sum2(legs, gens, slotnames=None, inj=None, s2=None, s2inj=None, what=('fin',)):
    nl = len(legs)
    slotnames = slotnames or ['g%d' % g for g in range(len(gens))]
    odd_legs = [i for i in range(nl) if SA.PARITY_T[legs[i]['t']] == 1]
    ghosts = [slotnames[g] for g in range(len(gens)) if gens[g].odd == 0]
    if s2 is not None:
        ghosts = []
    canon = [('L', i) for i in odd_legs] + [('G', gname) for gname in reversed(ghosts)]
    rank = {s: k for k, s in enumerate(canon)}
    res = {}
    for st in SA.partitions(legs, gens, s2):
        nb = len(st)
        items = []
        for b in st:
            if b[0] == 'I1':
                items.append([('I1', b[1])])
            elif b[0] == 'I2':
                items.append([('I2', b[1], b[2]), ('I2', b[2], b[1])])
            else:
                items.append([b])
        for perm in itertools.permutations(range(nb)):
            seqs = [items[k] for k in perm]
            for choice in itertools.product(*seqs):
                blks, P0s, P1s, syms, cw = [], [], [], [], []
                for d in choice:
                    if d[0] == 'I1':
                        L = legs[d[1]]
                        blks.append(SA.cubic_I(L, d[1])); P0s.append(L['p0']); P1s.append(L['p1'])
                        if SA.PARITY_T[L['t']]:
                            syms.append(('L', d[1]))
                        cw.append(d[1])
                    elif d[0] == 'I2':
                        L1, L2 = legs[d[1]], legs[d[2]]
                        blks.append(SA.quartic_I(L1, L2, d[1], d[2])); P0s.append(L1['p0'] + L2['p0'])
                        P1s.append(L1['p1'] + L2['p1']); cw += [d[1], d[2]]
                    elif d[0] == 'S2':
                        g = d[1]
                        r0, r1 = _inj(inj, g)
                        blk, rr0, rr1 = SA.S_block(gens[g], slotnames[g], r0, r1)
                        blks.append(blk); P0s.append(rr0); P1s.append(rr1)
                        if gens[g].odd == 0:
                            syms.append(('G', slotnames[g]))
                    elif d[0] == 'S3':
                        g, i = d[1], d[2]
                        L = legs[i]
                        r0, r1 = _inj(inj, g)
                        blks.append(SA.S3_block(gens[g], slotnames[g], L, i))
                        rr0 = L['p0'] + (np.asarray(r0, complex) if r0 is not None else 0)
                        rr1 = L['p1'] + (np.asarray(r1, int) if r1 is not None else 0)
                        P0s.append(rr0); P1s.append(rr1)
                        if gens[g].odd == 0:
                            syms.append(('G', slotnames[g]))
                        cw.append(i)
                    elif d[0] == 'X2':
                        r0, r1 = (s2inj if s2inj is not None else (None, None))
                        blk, rr0, rr1 = SA.S_block(s2, 'X2', r0, r1)
                        blks.append(blk); P0s.append(rr0); P1s.append(rr1)
                sign = SA.perm_sign([rank[s] for s in syms])
                v = SA.eval_word(blks, P0s, P1s, sign, what)
                if v is None:
                    continue
                key = SA.canon_word(tuple(cw))
                acc = res.setdefault(key, {w: {0: SA.vzero(), 1: SA.vzero()} for w in what})
                for w in what:
                    for tt in (0, 1):
                        acc[w][tt] = SA.vadd(acc[w][tt], v[w][tt])
    return res


def legs_shift(L, r0=None, r1=None):
    L2 = [dict(l) for l in L]
    last = dict(L2[-1])
    if r0 is not None:
        last['p0'] = last['p0'] - np.asarray(r0, dtype=complex)
    if r1 is not None:
        last['p1'] = last['p1'] - np.asarray(r1, dtype=int)
    L2[-1] = last
    return L2


def lagrange_d1(h):
    pts = list(range(-h, h + 1))
    w = {}
    for j in pts:
        num = [Fraction(1)]; den = Fraction(1)
        for i in pts:
            if i == j:
                continue
            num = [Fraction(0)] + num
            for k in range(len(num) - 1):
                num[k] = num[k] - i * num[k + 1]
            den *= (j - i)
        w[j] = num[1] / den
    return w
