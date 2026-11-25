"""Exact graded-commutative polynomial algebra with Gaussian-rational
coefficients: multiplication, left derivatives, derivations and automorphisms
induced by linear maps, the BV Laplacian and second-order contraction operators.

A polynomial is a dict {monomial: GQ}; a monomial is an ascending tuple of
generator indices (even generators may repeat, odd ones may not).
"""
from fractions import Fraction as Fr


class GQ:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = Fr(re), Fr(im)

    def __add__(s, o):
        if getattr(o, "is_ring", False):
            return NotImplemented          # polynomial coefficients handle the sum
        o = gq(o); return GQ(s.re + o.re, s.im + o.im)
    __radd__ = __add__

    def __neg__(s):
        return GQ(-s.re, -s.im)

    def __sub__(s, o):
        if getattr(o, "is_ring", False):
            return NotImplemented
        o = gq(o); return GQ(s.re - o.re, s.im - o.im)

    def __rsub__(s, o):
        return gq(o) - s

    def __mul__(s, o):
        if not isinstance(o, (GQ, int, Fr)) and not hasattr(o, "as_real_imag"):
            return NotImplemented          # let matrix-valued fields handle scalar * field
        o = gq(o); return GQ(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = gq(o); n = o.re * o.re + o.im * o.im
        return s * GQ(o.re / n, -o.im / n)

    def __eq__(s, o):
        o = gq(o); return s.re == o.re and s.im == o.im

    def __bool__(s):
        return s.re != 0 or s.im != 0

    def __repr__(s):
        return f"({s.re}+{s.im}i)" if s.im else f"{s.re}"


def gq(x):
    if isinstance(x, GQ) or getattr(x, "is_ring", False):
        return x
    if isinstance(x, (int, Fr)):
        return GQ(x)
    re, im = x.as_real_imag()          # exact sympy number
    return GQ(Fr(int(re.p), int(re.q)), Fr(int(im.p), int(im.q)))


class Space:
    """generators with parities, and the conjugate (field, antifield) pairs"""

    def __init__(self, par, pairs):
        self.par, self.pairs, self.n = list(par), list(pairs), len(par)

    # ---- monomials ----
    def mmul(self, a, b):
        """ordered product of two canonical monomials -> (sign, monomial) or None"""
        par = self.par
        out, sign = list(a), 1
        for g in b:
            pos = len(out)
            while pos > 0 and out[pos - 1] > g:
                pos -= 1
            if par[g]:
                if pos > 0 and out[pos - 1] == g:
                    return None
                if sum(par[h] for h in out[pos:]) % 2:
                    sign = -sign
            out.insert(pos, g)
        return sign, tuple(out)

    # ---- polynomials ----
    @staticmethod
    def clean(p):
        return {m: c for m, c in p.items() if c}

    def add(self, *ps):
        out = {}
        for p in ps:
            for m, c in p.items():
                out[m] = out[m] + c if m in out else gq(c)
        return self.clean(out)

    def scale(self, c, p):
        c = gq(c)
        return self.clean({m: c * v for m, v in p.items()})

    def sub(self, a, b):
        return self.add(a, self.scale(-1, b))

    def mul(self, a, b):
        out = {}
        for ma, ca in a.items():
            for mb, cb in b.items():
                r = self.mmul(ma, mb)
                if r is None:
                    continue
                s, m = r
                v = ca * cb * s
                out[m] = out[m] + v if m in out else v
        return self.clean(out)

    def parity(self, p):
        ps = {sum(self.par[g] for g in m) % 2 for m in p}
        assert len(ps) <= 1, "inhomogeneous parity"
        return ps.pop() if ps else 0

    def dl(self, g, p):
        """left derivative with respect to generator g"""
        par, out = self.par, {}
        for m, c in p.items():
            if g not in m:
                continue
            k = m.index(g)
            if par[g]:
                s = -1 if sum(par[h] for h in m[:k]) % 2 else 1
                mult = 1
            else:
                s, mult = 1, m.count(g)
            mm = m[:k] + m[k + 1:]
            v = c * (s * mult)
            out[mm] = out[mm] + v if mm in out else v
        return self.clean(out)

    def derivation(self, T, pd):
        """derivation of parity pd acting on generators by D z_i = sum_j z_j T[j][i];
        T is given column-wise: T[i] = {j: coeff}."""
        par = self.par

        def D(p):
            out = {}
            for m, c in p.items():
                for k, g in enumerate(m):
                    col = T.get(g)
                    if not col:
                        continue
                    s0 = -1 if (pd and sum(par[h] for h in m[:k]) % 2) else 1
                    for j, tc in col.items():
                        r = self.mmul(m[:k], (j,))
                        if r is None:
                            continue
                        s1, mid = r
                        r2 = self.mmul(mid, m[k + 1:])
                        if r2 is None:
                            continue
                        s2, mm = r2
                        v = c * tc * (s0 * s1 * s2)
                        out[mm] = out[mm] + v if mm in out else v
            return self.clean(out)
        return D

    def automorphism(self, U):
        """even algebra automorphism z_i -> sum_j z_j U[j][i] (column-wise dict)"""
        def A(p):
            out = {}
            for m, c in p.items():
                acc = {(): gq(1)}
                for g in m:
                    acc = self.mul(acc, {(j,): tc for j, tc in U[g].items()})
                    if not acc:
                        break
                out = self.add(out, self.scale(c, acc))
            return out
        return A

    def laplacian(self, sign=1):
        """Delta_0 = sign * sum over pairs (-1)^{|Phi|} d_l/dPhi d_l/dPhi^+"""
        def L(p):
            out = {}
            for f, a in self.pairs:
                t = self.dl(f, self.dl(a, p))
                if t:
                    out = self.add(out, self.scale(sign * (-1 if self.par[f] else 1), t))
            return out
        return L

    def bracket(self, Delta):
        """(F,G) defined from Delta(FG) = (Delta F)G + (-1)^F F Delta G + (-1)^F (F,G)"""
        def br(F, G):
            eF = -1 if self.parity(F) else 1
            t = self.sub(Delta(self.mul(F, G)), self.mul(Delta(F), G))
            t = self.sub(t, self.scale(eF, self.mul(F, Delta(G))))
            return self.scale(eF, t)
        return br

    def monomials(self, maxdeg):
        """all canonical monomials of degree <= maxdeg"""
        res = [()]
        frontier = [()]
        for _ in range(maxdeg):
            new = []
            for m in frontier:
                start = m[-1] if m else 0
                for g in range(start, self.n):
                    if m and g == m[-1] and self.par[g]:
                        continue
                    new.append(m + (g,))
            res += new
            frontier = new
        return res
