"""Lane W2: engine side of the arity-two equations on two legs in frame Psi (and in the former gauge fixing for the
pullback comparisons).  Closed defect cycles of sa_core.cycle_sum on the 56-space of hk2 (mode 'new' = frame Psi).

Odd-odd pairs (xi1, xi2): generating cochain J = I + c S(xi1) + c' S(xi2) - c c' S^(2)_Psi(xi1, xi2) (commuting CE
coordinates; the sign is the one forced by the classical master equation, gate G-MME2 of w2_tasks):
    Ob2 = -(two-letter cycles with S(xi1), S(xi2)) + (cycles with one S^(2)_Psi block)
S^(2)_Psi = S^(2) o j - int (cbar, iota_u d cbar), u = Gamma(xi1, xi2)|_V (hk2.s2cb_term, coefficient -1).
Odd-even pairs (xi, y), y even without position part: theory = (-1)^{|xi|} x (coefficient of theta.. c^y c^x) = -raw.
Values: canonical alpha (translation-invariant pairs), units u, 5-vectors on (1, log2, log3, log5, log7)."""
import os, json, time
import numpy as np
import hk2 as H
SA, SO = H.SA, H.SO
OUT = os.path.join(H.OUTD, 'w2')
os.makedirs(OUT, exist_ok=True)
SB = [np.asarray(m) for m in H.S1.SB]
SS = [np.asarray(m) for m in H.S1.SS]


def gam(Q1, Q2):
    return np.array([np.asarray(Q1) @ SB[M] @ np.asarray(Q2) for M in range(10)])


def s2_terms(Q1, Q2, cbcb=True):
    """S^(2)(Q1,Q2) canonical vertex functions (scaled x2; ca_s2 of the action-side completion) + cbar cbar term"""
    G12 = gam(Q1, Q2)
    Gs = sum(G12[M] * SS[M].T for M in range(10))
    Q1 = np.asarray(Q1, dtype=complex); Q2 = np.asarray(Q2, dtype=complex)
    def fll(pols, moms):
        w1, w2 = pols
        a = np.einsum('iAe,AB,jBe->ij', w1, Gs, w2, optimize=True)
        q1w1 = np.einsum('A,iAe->ie', Q1, w1); q2w2 = np.einsum('A,jAe->je', Q2, w2)
        q1w2 = np.einsum('A,jAe->je', Q1, w2); q2w1 = np.einsum('A,iAe->ie', Q2, w1)
        b = np.einsum('ie,je->ij', q1w1, q2w2) + np.einsum('ie,je->ij', q2w1, q1w2)
        return a - b
    def fAc(pols, moms):
        Ap, cs = pols
        return -2 * np.einsum('M,iMe,je->ij', G12, Ap, cs, optimize=True)
    T = {'S2ll': (['ls', 'ls'], fll), 'S2Ac': (['A', 'cs'], fAc)}
    if cbcb and H.STATE['mode'] == 'new':
        T.update(H.s2cb_term(G12[:4], coef=-1))
    return T


def gen_s2(Q1, Q2, cbcb=True):
    return SA.gen_from_terms('S2', s2_terms(Q1, Q2, cbcb), 0)


def v5(d):
    return [[str(x[0]), str(x[1])] for x in d]


def leg(t, pol, p):
    return SA.leg(t, np.asarray(pol, dtype=complex), np.asarray(p))


def pair_oddodd(L, xi1, xi2, cbcb=True, what=('fin', ('pole', 1))):
    r2 = SA.cycle_sum(L, [SA.gen_odd(xi1, 'x1'), SA.gen_odd(xi2, 'x2')], slotnames=['x1', 'x2'], what=what)
    r1 = SA.cycle_sum(L, [], s2=gen_s2(xi1, xi2, cbcb), what=what)
    out = {}
    for w, wn in (('fin', '0'), (('pole', 1), '1')):
        a2 = SO.reduce_colour(r2, 2, w, 0).get('(Y0,Y1)', SA.vzero())
        a1 = SO.reduce_colour(r1, 2, w, 0).get('(Y0,Y1)', SA.vzero())
        out[wn] = SA.vadd(SA.vscale(a2, (-1, 0)), a1)
        out[wn + '_two'] = a2
        out[wn + '_s2'] = a1
    return out


def pair_oddeven(L, xi, gen_y, what=('fin', ('pole', 1))):
    r = SA.cycle_sum(L, [SA.gen_odd(xi, 'x'), gen_y], slotnames=['x', 'y'], what=what)
    out = {}
    for w, wn in (('fin', '0'), (('pole', 1), '1')):
        a = SO.reduce_colour(r, 2, w, 0).get('(Y0,Y1)', SA.vzero())
        out[wn] = SA.vscale(a, (-1, 0))
    return out


class Rng:
    def __init__(self, seed):
        self.r = np.random.default_rng(seed)

    def mom(self, lo=-2, hi=3):
        while True:
            p = self.r.integers(lo, hi, size=4)
            if p @ p and (p == 0).sum() <= 1:
                return p

    def pol(self, t):
        B = H.E.BASIS[t]
        while True:
            c = self.r.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)


def run_configs(tag, sectors, moms, npol, fn, seed, log=print):
    """configs: for every sector (t1, t2), every momentum in moms and npol[sector] random polarisation pairs:
    value = fn(L) (dict of 5-vectors).  Cached in out.nosync/w2/<tag>.json (resumable)."""
    path = os.path.join(OUT, tag + '.json')
    data = json.load(open(path)) if os.path.exists(path) else {}
    R = Rng(seed)
    for (t1, t2) in sectors:
        key = '%s|%s' % (t1, t2)
        recs = data.get(key, [])
        n = npol.get((t1, t2), npol.get('default', 4)) if isinstance(npol, dict) else npol
        want = [(mi, k) for mi in range(len(moms)) for k in range(n)]
        done = {(r['mi'], r['k']) for r in recs}
        t0 = time.time()
        for (mi, k) in want:
            u1, u2 = R.pol(t1), R.pol(t2)          # drawn in a fixed order: reproducible
            if (mi, k) in done:
                continue
            p = np.asarray(moms[mi])
            L = [leg(t1, u1, p), leg(t2, u2, -p)]
            v = fn(L)
            recs.append({'mi': mi, 'k': k, 'p': [int(x) for x in p], 'u1': [[z.real, z.imag] for z in u1],
                         'u2': [[z.real, z.imag] for z in u2], 'val': {kk: v5(vv) for kk, vv in v.items()}})
            data[key] = recs
            json.dump(data, open(path, 'w'))
        log('  %s sector %s: %d configs (%.1f s)' % (tag, key, len(recs), time.time() - t0))
    return data
