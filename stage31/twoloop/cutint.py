#!/usr/bin/env python3
"""Stage 31, two loops: numerical value of the cut integral

    I_c(Lam) = int_{[1,Lam]^4} [F(1,u) - F(0,u)] d^4u,     F = n(t) / U(t)^6  homogeneous of degree -4,

(t_c = u_0 the cut line, u_r the four propagator lines) for Lam = oo by the projective formula

    I_c(oo) = int_{x in Delta^4, x_0 <= min_r x_r} d_0F(x) log(min_r x_r / x_0) d^4x
            = sum_s int_0^1 da (-log a) int_{[1,oo)^3} d_0F(x_0 = a, x_s = 1, x_r) prod dx_r     (sector s = argmin),

(from F(1,u) - F(0,u) = int_0^1 d_0F(u_0,u) du_0 and u = rho x: the rho-integral of the degree -5 form gives
log(min/x_0)), with x_r = 1/w_r, and for finite Lam by the weight min(-log a, log Lam + log min_r w_r)_+.
Tanh-sinh in each of the four variables.  The integrand is evaluated at the normalized point x/|x| (homogeneity),
so no overflow or cancellation occurs at large u.
"""
import itertools, math, time
import numpy as np
import sympy as sp
import integ as IG


def ts(n, h):
    return IG.ts_nodes(n, h)


def make_dF(nexpr, Uexpr, tsyms, cut):
    """numpy function of the 5 proper times (cut first) for d_0F, F = n/U^6, evaluated on normalized points"""
    t0 = tsyms[cut]
    others = [t for lab, t in tsyms.items() if lab != cut]
    dn, dU = sp.diff(nexpr, t0), sp.diff(Uexpr, t0)
    args = [t0] + others
    fn = sp.lambdify(args, nexpr, "numpy")
    fdn = sp.lambdify(args, dn, "numpy")
    fU = sp.lambdify(args, Uexpr, "numpy")
    fdU = sp.lambdify(args, dU, "numpy")

    def dF(Y):
        """Y on the simplex (sum 1)"""
        U = fU(*Y)
        return (fdn(*Y) * U - 6 * fn(*Y) * fdU(*Y)) / U ** 7
    return dF


def cut_integral(dF, n=40, h=None, lam=None, chunk=300000, xmin=1e-30):
    """I_c for Lam = oo (lam None) or finite lam.  dF takes normalized [x0, x1, x2, x3, x4] (x0 the cut line).
    In sector s: x_0 = a, x_s = 1, x_r = 1/w_r; with m = min(a?) no: m = min_r w_r the point is rescaled to
    X' = (a m, m at s, m / w_r), and d_0F(X) = m^5 d_0F(X'), X' -> X'/|X'| with the factor |X'|^-5; all products are
    taken in logarithms."""
    h = h or 6.0 / n
    x, xm, w = ts(n, h)
    keep = (x > xmin) & (xm > xmin)
    x, xm, w = x[keep], xm[keep], w[keep]
    N = len(x)
    total = 0.0
    lx, lw = np.log(x), np.log(w)
    grid = np.array(list(itertools.product(range(N), repeat=3)))
    for s in range(4):                   # which propagator line is the smallest (x_s = 1)
        for ia in range(N):
            for c0 in range(0, len(grid), chunk):
                g = grid[c0:c0 + chunk]
                lW = lw[ia] + lw[g[:, 0]] + lw[g[:, 1]] + lw[g[:, 2]]
                lws = [lx[g[:, j]] for j in range(3)]           # log w_r
                lm = np.minimum(np.minimum(lws[0], lws[1]), lws[2])
                Xr = [np.exp(lm - v) for v in lws]               # m / w_r  in (0, 1]
                m = np.exp(lm)
                X = [x[ia] * m]
                it = iter(Xr)
                for r in range(4):
                    X.append(m if r == s else next(it))
                S = sum(X)
                Y = [v / S for v in X]
                lfac = 5 * lm - 2 * (lws[0] + lws[1] + lws[2]) - 5 * np.log(S)
                if lam is None:
                    wt = -lx[ia]
                else:
                    wt = np.clip(np.minimum(-lx[ia], np.log(lam) + lm), 0, None)
                total += np.sum(np.exp(lW + lfac) * wt * dF(Y))
    return total


def cut_integral_sd(dF, n=30, h=None, lam=None, chunk=400000, xmin=1e-14, sectors=None):
    """Same integral with a full ordering of the propagator lines (24 sectors s, pi):
    x_0 = a, x_s = 1 <= x_pi1 = 1/v1 <= x_pi2 = x_pi1/v2 <= x_pi3 = x_pi2/v3, (a, v) in (0,1]^4.
    After rescaling by m = v1 v2 v3 the integrand is (-log a) v1 v2^2 v3^3 d_0F(Y) / S^5 with
    Y = (a m, m, v2 v3, v3, 1)/S, S = sum: every factor is bounded and the singular strata are products.
    Finite lam: weight min(-log a, log lam + log m)_+  (x_max = 1/m)."""
    h = h or 6.0 / n
    x, xm, w = ts(n, h)
    keep = (x > xmin) & (xm > xmin)
    x, w = x[keep], w[keep]
    N = len(x)
    lx = np.log(x)
    grid = np.array(list(itertools.product(range(N), repeat=4)))
    total = 0.0
    sec = sectors or [(s, p) for s in range(4) for p in itertools.permutations([r for r in range(4) if r != s])]
    for c0 in range(0, len(grid), chunk):
        g = grid[c0:c0 + chunk]
        a, v1, v2, v3 = (x[g[:, j]] for j in range(4))
        W = w[g[:, 0]] * w[g[:, 1]] * w[g[:, 2]] * w[g[:, 3]]
        m = v1 * v2 * v3
        S = a * m + m + v2 * v3 + v3 + 1.0
        base = W * v1 * v2 ** 2 * v3 ** 3 / S ** 5
        if lam is None:
            wt = -lx[g[:, 0]]
        else:
            wt = np.clip(np.minimum(-lx[g[:, 0]], np.log(lam) + np.log(m)), 0, None)
        vals = {0: a * m / S}
        for s, p in sec:
            Y = [None] * 5
            Y[0] = a * m / S
            Y[1 + s] = m / S
            Y[1 + p[0]] = v2 * v3 / S
            Y[1 + p[1]] = v3 / S
            Y[1 + p[2]] = 1.0 / S
            total += np.sum(base * wt * dF(Y))
    return total


def make_dF_k(nexpr, Uexpr, tsyms, cut, k):
    """d_0 F on normalized points for F = n / U^k (n homogeneous of degree 2k - 4)"""
    t0 = tsyms[cut]
    others = [t for lab, t in tsyms.items() if lab != cut]
    dn, dU = sp.diff(nexpr, t0), sp.diff(Uexpr, t0)
    args = [t0] + others
    fn = sp.lambdify(args, nexpr, "numpy")
    fdn = sp.lambdify(args, dn, "numpy")
    fU = sp.lambdify(args, Uexpr, "numpy")
    fdU = sp.lambdify(args, dU, "numpy")

    def dF(Y):
        Uv = fU(*Y)
        return (fdn(*Y) * Uv - k * fn(*Y) * fdU(*Y)) / Uv ** (k + 1)
    return dF
