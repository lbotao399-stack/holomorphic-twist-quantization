"""hk2mode.py -- the exact mode model of the Part-C engine (sa_mode / s2_ga / grass, manuscript bracket of
Def c1-bracket, Q = {S_free, -}) extended by the reduced antighost pair (cbar odd, cbar^* even) of ~/N4_BV_HK2/gf.

gf = 'old': S_free = -1/4 int(dA,dA) + 1/2 int(lam, dslash lam) + int(dc, A^*)   (the former free action)
gf = 'new': S_free^Psi = S_free(A^* -> A^* - d cbar) - 1/4 int (cbar^* + d^*A|_V, cbar^* + d^*A|_V)
          = old - int(dc, d cbar) - 1/4 int(cbar^*,cbar^*) - 1/2 int(cbar^*, d^*A|_V) - 1/4 int(d^*A|_V, d^*A|_V)
Delta_0 includes the pair (cbar^*, cbar) with the same kernel as (c^*, c) (K0hat(cb,cbs) = K0hat(cbs,cb) = -1,
freecx.K0hat).  Values: coefficient of the odd leg parameters in leg order, colour e_0 (stripped (Y0,Y1) -> 1)."""
from fractions import Fraction
import numpy as np
import hk2 as H
import sa_mode as MD
C2, GM, GA = MD.C2, MD.GM, MD.GA
Q2 = H.C.Q2
SF = H.SF

if 'cb' not in C2.TYPES:
    C2.TYPES.extend(['cb', 'cbs'])
    C2.PARITY['cb'] = 1; C2.PARITY['cbs'] = 0
    C2.SHAPE['cb'] = (C2.D,); C2.SHAPE['cbs'] = (C2.D,)
    C2.SIZE['cb'] = C2.D; C2.SIZE['cbs'] = C2.D
SCAL = ('c', 'cs', 'cb', 'cbs')
SHP = dict(MD.SHP); SHP['cb'] = 1; SHP['cbs'] = 1


class Model56(GM.Model):
    def __init__(self, moms, gf='new'):
        super().__init__(moms)
        self.gf = gf

    def quad(self, name, pairs):
        new = ('dcdcb', 'cbscbs', 'cbsdsA', 'cbscb', 'cbdsA', 'AVdcb')
        if name not in new:
            return super().quad(name, pairs)
        acc = {}
        G = C2.G; D = C2.D
        gnz = np.argwhere(G != 0)
        for (m1, m2) in pairs:
            p1, p2 = self.moms[m1], self.moms[m2]
            if (p1 + p2).any():
                continue
            for (a, b) in gnz:
                g = GM.q2(G[a, b])
                if name == 'dcdcb':          # int (dc, d cbar)
                    self.add(acc, g * (-int(p1 @ p2)), [self.y('c', (a,), m1), self.y('cb', (b,), m2)])
                elif name == 'cbscbs':       # int (cbar^*, cbar^*)
                    self.add(acc, g, [self.y('cbs', (a,), m1), self.y('cbs', (b,), m2)])
                elif name == 'cbsdsA':       # int (cbar^*, d^*A|_V), d^*A -> -i p.A
                    for mu in range(4):
                        if p2[mu]:
                            self.add(acc, g * Q2(0, -int(p2[mu])), [self.y('cbs', (a,), m1), self.y('A', (mu, b), m2)])
                elif name == 'cbscb':        # int (cbar^*, cbar)
                    self.add(acc, g, [self.y('cbs', (a,), m1), self.y('cb', (b,), m2)])
                elif name == 'cbdsA':        # int (cbar, d^*A|_V)
                    for mu in range(4):
                        if p2[mu]:
                            self.add(acc, g * Q2(0, -int(p2[mu])), [self.y('cb', (a,), m1), self.y('A', (mu, b), m2)])
                elif name == 'AVdcb':        # int (A|_V, d cbar)
                    for mu in range(4):
                        if p2[mu]:
                            self.add(acc, g * Q2(0, int(p2[mu])), [self.y('A', (mu, a), m1), self.y('cb', (b,), m2)])
        return self.ga(acc)

    def S_free(self, pairs):
        S = super().S_free(pairs)
        if self.gf == 'new':
            S = S - self.quad('dcdcb', pairs) + self.quad('cbscbs', pairs) * Fraction(-1, 4) \
                + self.quad('cbsdsA', pairs) * Fraction(-1, 2) + self.quad('dsAdsA', pairs) * Fraction(-1, 4)
        return S

    def Delta0(self, F, modes_pm):
        out = super().Delta0(F, modes_pm)
        D = C2.D
        for (m, mm_) in modes_pm:
            for a in range(D):
                for b in range(D):
                    gi = C2.GINV[a, b]
                    if gi == 0:
                        continue
                    d = F.dleft(self.y('cb', (b,), mm_))
                    if not d.t:
                        continue
                    out = out + d.dleft(self.y('cbs', (a,), m)) * GM.q2(gi)
        return out

    def Q_var(self, v, Sfree, modes_pm):
        if v not in self.Qy:
            t, i, mo = self.inv[v]
            D = C2.D
            pm = dict(modes_pm)
            P = {'A': 'As', 'As': 'A', 'ls': 'l', 'l': 'ls', 'cs': 'c', 'c': 'cs', 'cbs': 'cb', 'cb': 'cbs'}
            even = {'A': True, 'As': False, 'ls': True, 'l': False, 'cs': True, 'c': False, 'cbs': True, 'cb': False}
            idx = np.unravel_index(i, C2.SHAPE[t])
            a = idx[-1]; rest = idx[:-1]
            partner = P[t]; mo2 = pm[mo]
            Sy = Sfree * GA.var(v)
            out = GA()
            for b in range(D):
                gi = C2.GINV[a, b] if even[t] else C2.GINV[b, a]
                if gi == 0:
                    continue
                w = self.y(partner, tuple(rest) + (b,), mo2)
                xv, xiv = (v, w) if even[t] else (w, v)
                d = Sy.dleft(xiv)
                if d.t:
                    out = out + d.dleft(xv) * GM.q2(gi)
            self.Qy[v] = out
        return self.Qy[v]


class MM56:
    """two-mode model p, -p in frame gf ('old' / 'new')"""

    def __init__(self, p, gf='new'):
        p = np.asarray(p, dtype=int)
        self.M = Model56([p, -p], gf)
        self.pairs = [(0, 1), (1, 0)]
        self.pm = [(0, 1), (1, 0)]
        self.Sfree = self.M.S_free(self.pairs)

    def quad(self, s1, s2, fn):
        """int sum_{i,j} fn(i, j, p1, p2) (phi1_i, phi2_j), colour pairing G (as sa_mode.MM.quad)"""
        acc = {}
        G = C2.G; D = C2.D
        gnz = np.argwhere(G != 0)
        for (m1, m2) in self.pairs:
            p1, p2 = self.M.moms[m1], self.M.moms[m2]
            for i in range(SHP[s1]):
                for j in range(SHP[s2]):
                    c = fn(i, j, p1, p2)
                    if c == 0:
                        continue
                    for (a, b) in gnz:
                        ia = (i, a) if s1 not in SCAL else (a,)
                        jb = (j, b) if s2 not in SCAL else (b,)
                        self.M.add(acc, SF.q2(c) * GM.q2(G[a, b]), [self.M.y(s1, ia, m1), self.M.y(s2, jb, m2)])
        return self.M.ga(acc)

    def named(self, name):
        return self.M.quad(name, self.pairs)

    def Q(self, F):
        return self.M.Q_apply(F, self.Sfree, self.pm)

    def br(self, F, G_, pf):
        return self.M.bracket0(F, G_, pf, self.pm)

    def value(self, F, legs):
        rs = GM.rvars(len(legs))
        L = []
        odd = []
        for k, (s, pol) in enumerate(legs):
            full = np.zeros(C2.SHAPE[s], dtype=complex)
            if s in SCAL:
                full[0] = pol[0]
            else:
                full[:, 0] = pol
            r = rs[k] if C2.PARITY[s] else None
            if r is not None:
                odd.append(r)
            L.append((s, full, k, r))
        sub = self.M.subst(F, L, [0, 1])
        return GM.coeff(sub, odd)
