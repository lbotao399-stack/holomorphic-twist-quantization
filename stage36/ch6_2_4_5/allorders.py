#!/usr/bin/env python3
"""Stage 36: all-order (eps -> 0) local parts of a one-loop polygon with ONE cut line, Costello heat kernel.

Cut line c carries exp(-eps k_c^2) - 1 (= K_eps - K_0), the other E-1 lines int_eps^L exp(-tau k^2) dtau.
After the Gaussian q-integral (stage24/oneloop_int.integrand) every term is tau_c^{e_c} prod tau_free^{i} u^m times a
power of (u beta^2 - gamma); rescaling every tau by eps shows that each term is EXACTLY homogeneous, eps^{-k}, with
k = n + 3 - E - j (n Wick pairs, j powers of the exponent).  Hence the eps -> 0 limit at fixed L is

    sum_{k >= 1} eps^{-k} C_k  +  C_0  +  o(1),       C_k = int_{[1,oo)^{E-1}} [f(1,t) - f(0,t)] dt  (convergent),

and NO log(eps) can occur in a cut graph: the parameter integral of order k >= 1 converges (nu >= k), and at k = 0 the
logarithms of f(1) and f(0) carry the same coefficient and leave only log((n_f+1)/n_f) (log(3/2) for a triangle).
Terms with k < 0 vanish as eps log eps or eps L^{|k|-1}.  `cut_parts` returns C_k for k = 0..kmax (C_0 with the
symbol LOG[E-1]) and asserts the absence of log(eps) at every k >= 1.
Cross-checked against stage12 (IntegralTable, k = 0, 1) in `selftest()`; numerically in check_cut_scaling.py.
"""
from pathlib import Path
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "stage24"))
import oneloop_int as OI  # noqa: E402

LOG = OI.LOG


def cut_parts(alpha, shifts, kmax):
    """{k: {cut line c: value}}: coefficient of eps^{-k} (k >= 1) and the finite part (k = 0)"""
    E = len(shifts)
    assert all(x == 0 for x in shifts[0])
    out = {}
    for k in range(kmax + 1):
        expr, tau = OI.integrand(alpha, shifts, 3 - E - k)
        res = {c: sp.Integer(0) for c in range(1, E + 1)}
        if expr != 0:
            gens = list(tau[1:]) + [OI.U]
            for mon, cf in sp.Poly(expr, *gens).terms():
                exps = (0,) + tuple(mon[:-1])
                m = mon[-1]
                assert sum(exps) == m - E + 1 - k, ("not homogeneous", exps, m, k)
                for c in range(1, E + 1):
                    r, lg = OI.placement(exps, c, m)
                    assert lg is not None, "log(eps) would survive"
                    if k >= 1:
                        assert lg == 0, "log in a divergent coefficient"
                    res[c] += cf * (r + lg * LOG[E - 1])
        out[k] = {c: sp.expand(v) for c, v in res.items()}
    return out


class AllOrders:
    """engine Exact coefficient (polynomial in q, b, c, couplings) -> {k: sympy} for a fixed cut line"""

    def __init__(self, shifts, base):
        self.shifts = [list(s) for s in shifts]
        self.base = base            # the engine ring symbols (q0..3, b0..3, c0..3, g, y, ybar, unused)
        self.cache = {}

    def _parts(self, alpha, kmax):
        key = (alpha, kmax)
        if key not in self.cache:
            self.cache[key] = cut_parts(alpha, self.shifts, kmax)
        return self.cache[key]

    def integrate(self, coefficient, c):
        tot = {}
        for part, factor in ((coefficient.a, 1), (coefficient.b, sp.sqrt(2))):
            for exponent, number in part.t.items():
                alpha = tuple(exponent[:4])
                kmax = sum(alpha) // 2 + max(0, 3 - len(self.shifts))
                vals = self._parts(alpha, kmax)
                rest = sp.Rational(number.re.numerator, number.re.denominator) + \
                    sp.I * sp.Rational(number.im.numerator, number.im.denominator)
                for v, kk in zip(self.base[4:], exponent[4:]):
                    rest *= v ** kk
                for k, d in vals.items():
                    if d[c] != 0:
                        tot[k] = tot.get(k, 0) + factor * rest * d[c]
        return {k: sp.expand(v) for k, v in tot.items() if sp.expand(v) != 0}


def selftest():
    """k = 0, 1 against stage12 IntegralTable on random monomials (E = 3, shifts 0, b, b + c)"""
    sys.path.insert(0, str(ROOT / "stage12"))
    import integrals as IN
    BS, CS = IN.BS, IN.CS
    shifts = [[0, 0, 0, 0], list(BS), [x + y for x, y in zip(BS, CS)]]
    ok = True
    for alpha in [(0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (2, 0, 0, 0), (2, 1, 0, 1), (1, 1, 1, 1), (3, 0, 1, 0),
                  (2, 2, 0, 0), (0, 2, 1, 1), (3, 1, 0, 0)]:
        mine = cut_parts(alpha, shifts, sum(alpha) // 2)
        ref = IN.local_parts(alpha)
        dref = IN.divergent_parts(alpha)
        for c in (1, 2, 3):
            r, l = ref[c]
            good = sp.expand(mine[0][c] - (sp.sympify(r) + sp.sympify(l) * LOG[2])) == 0
            good &= sp.expand(mine.get(1, {c: 0})[c] - sp.sympify(dref[c])) == 0
            ok &= good
            if not good:
                print("MISMATCH", alpha, c, mine, ref[c], dref[c])
    return ok


if __name__ == "__main__":
    print("all-order cut parts agree with stage12 at k = 0, 1:", selftest())
