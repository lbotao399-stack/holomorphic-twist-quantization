"""Lane W2: fast matrix calculus for quadratic (two-leg) translation-invariant functionals in frame Psi, calibrated
on the exact mode model (hk2mode.MM56: manuscript bracket of Def c1-bracket, Q_Psi = {S_free^Psi, -}).

In the two-mode model (modes 0: momentum p, 1: -p; su(2) colour, orthonormal metric G = 1) a colour-singlet quadratic
functional is F = sum_{a} sum_{ij} C_ij y(i,a,0) y(j,a,1) (all GA keys are (mode-0 variable, mode-1 variable) since mode-0
variables have the smaller ids).  C is a 56 x 56 matrix in the engine layout (c 0 | A 1-10 | A^* 11-20 | lam 21-36 |
lam^* 37-52 | c^* 53 | cbar 54 | cbar^* 55).  Rules (derived from the left-derivation property, gated against the GA):
  Q F            : C -> q0^T C + Pi C q1                         (Q y_v = sum_w q_m[v,w] y_w at mode m)
  {G, F}, |G|=g  : C -> g0^T C + Pi^{g+1} C g1                   (y_v -> bracket0(G, y_v))
  value on legs (u1 at p, u2 at -p, colour e_0): u1^T C[block1, block2] u2  (coefficient of the odd leg parameters in
  leg order; the engine's value convention)."""
import numpy as np
from fractions import Fraction
import hk2 as H
import hk2mode as HM
from grass import GA
C2 = HM.C2
OFF = {'c': 0, 'A': 1, 'As': 11, 'l': 21, 'ls': 37, 'cs': 53, 'cb': 54, 'cbs': 55}
DIM = {'c': 1, 'A': 10, 'As': 10, 'l': 16, 'ls': 16, 'cs': 1, 'cb': 1, 'cbs': 1}
PAR = {'c': 1, 'A': 0, 'As': 1, 'l': 1, 'ls': 0, 'cs': 0, 'cb': 1, 'cbs': 0}
SCAL = ('c', 'cs', 'cb', 'cbs')
N = 56
PARV = np.zeros(N, dtype=int)
for _t, _o in OFF.items():
    PARV[_o:_o + DIM[_t]] = PAR[_t]
PI = np.diag([(-1.0) ** int(x) for x in PARV])
SLOT_OF_LT = dict(H.E.SLOT)


def i56(t, comp):
    return OFF[t] + comp


def _q2c(c):
    return complex(float(c.re), float(c.im))


class Sym:
    """matrix calculus at one momentum p (frame Psi by default)"""

    def __init__(self, p, gf='new'):
        self.p = np.asarray(p, dtype=int)
        self.mm = HM.MM56(self.p, gf)
        self.M = self.mm.M
        self._q = None

    # --------------------------------------------------------------------------------------- decoding
    def decode(self, v):
        t, f, m = self.M.inv[v]
        if t in SCAL:
            comp, col = 0, f
        else:
            comp, col = divmod(f, C2.D)
        return t, comp, col, m

    def var(self, t, comp, col, m):
        return self.M.y(t, (comp, col) if t not in SCAL else (col,), m)

    def from_ga(self, F, check=True):
        Cm = np.zeros((N, N), dtype=complex)
        seen = {}
        for key, c in F.t.items():
            if c.iszero():
                continue
            assert len(key) == 2, key
            v, w = key
            t1, c1, a1, m1 = self.decode(v)
            t2, c2, a2, m2 = self.decode(w)
            sgn = 1
            if m1 == 1 and m2 == 0:
                t1, c1, a1, m1, t2, c2, a2, m2 = t2, c2, a2, m2, t1, c1, a1, m1
                sgn = (-1) ** (PAR[t1] * PAR[t2])
            assert (m1, m2) == (0, 1), (m1, m2)
            assert a1 == a2, 'colour off-diagonal'
            k = (i56(t1, c1), i56(t2, c2))
            val = sgn * _q2c(c)
            if check:
                if k in seen:
                    assert abs(seen[k][0] - val) < 1e-9, ('colour-dependent coefficient', k)
                    seen[k][1] += 1
                    continue
                seen[k] = [val, 1]
            Cm[k] = val
        return Cm

    # --------------------------------------------------------------------------------------- linear maps
    def _linmap(self, fn):
        """g_m[v, w]: fn(GA.var(v)) = sum_w g_m[v, w] y_w, colour 0 inputs, both modes"""
        g = [np.zeros((N, N), dtype=complex), np.zeros((N, N), dtype=complex)]
        for t in OFF:
            for comp in range(DIM[t]):
                for m in (0, 1):
                    v = self.var(t, comp, 0, m)
                    X = fn(GA.var(v))
                    for key, c in X.t.items():
                        if c.iszero():
                            continue
                        assert len(key) == 1
                        t2, c2, a2, m2 = self.decode(key[0])
                        assert m2 == m and a2 == 0, (t, comp, m, t2, c2, a2, m2)
                        g[m][i56(t, comp), i56(t2, c2)] += _q2c(c)
        return g

    def qmaps(self):
        if self._q is None:
            self._q = self._linmap(lambda y: self.mm.Q(y))
        return self._q

    def Q(self, Cm):
        q0, q1 = self.qmaps()
        return q0.T @ Cm + PI @ Cm @ q1

    def brmaps(self, G_ga, pg):
        return self._linmap(lambda y: self.mm.br(G_ga, y, pg))

    @staticmethod
    def br(gmaps, pg, Cm):
        g0, g1 = gmaps
        P = PI if (pg + 1) % 2 else np.eye(N)
        return g0.T @ Cm + P @ Cm @ g1

    # --------------------------------------------------------------------------------------- values
    @staticmethod
    def value(Cm, t1, u1, t2, u2):
        """t1, t2: slots ('A', 'l', ...) or letter types ('AV', 'lamP', ...); u stripped slot vectors"""
        s1 = SLOT_OF_LT.get(t1, t1); s2 = SLOT_OF_LT.get(t2, t2)
        u1 = np.asarray(u1, dtype=complex).ravel(); u2 = np.asarray(u2, dtype=complex).ravel()
        blk = Cm[OFF[s1]:OFF[s1] + DIM[s1], OFF[s2]:OFF[s2] + DIM[s2]]
        return complex(u1 @ blk @ u2)


def cround(z, den=1 << 20):
    """complex -> (Fraction re, Fraction im) with a bounded denominator (asserts closeness)"""
    z = complex(z)
    re = Fraction(z.real).limit_denominator(den); im = Fraction(z.imag).limit_denominator(den)
    assert abs(float(re) - z.real) < 1e-7 and abs(float(im) - z.imag) < 1e-7, z
    return re, im
