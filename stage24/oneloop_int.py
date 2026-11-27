#!/usr/bin/env python3
"""Stage 24: exact local part of a one-loop polygon with E edges and one marked edge, for any polynomial numerator.

Same prescription as stage12/integrals.py (which treats E = 3 and the E = 2 bubble), for any E:
edge momenta k_e = q - s_e with s_1 = 0; the marked edge e_c carries exp(-eps k_c^2) - 1, the others
int_eps^oo exp(-tau k^2) dtau.  With T = sum tau_e, u = 1/T, beta = sum tau_e s_e, gamma = sum tau_e s_e^2,

    int d^4q/(2pi)^4 q^alpha exp(-sum tau_e k_e^2) = u^2/(16 pi^2) < (q + u beta)^alpha > exp(u beta^2 - gamma),
    <q_mu q_nu> = delta_{mu nu} u/2.

Scaling tau -> lambda tau: a term with n Wick pairs and j powers of (u beta^2 - gamma) scales as lambda^{j-n-2}; the
measure of the E-1 free parameters gives lambda^{E-1}.  Hence
    scale-invariant (L-independent, finite) part:  j = n + 3 - E;     coefficient of 1/eps:  j = n + 2 - E.
Parameter integrals (units eps = 1), n_f = E - 1 free edges, X = x + n_f:
    F(x) = int_{[1,oo)^{n_f}} prod t_e^{i_e} (x + sum t)^{-m}
         = sum_{a <= i} prod C(i_e, a_e) a_e!  Gamma(m - |a| - n_f)/Gamma(m)  X^{|a| + n_f - m},
and for the marked edge: no power of tau_c -> F(1) - F(0) (the terms with m = |a| + n_f give -log((n_f+1)/n_f)
prod a_e!/(m-1)!), a power of tau_c -> F(1).  E = 3 reproduces J, H of stage 12 (checked in main()).
Units 1/(16 pi^2).  Logarithms are returned as symbols LOG[n_f] = log((n_f+1)/n_f).
"""
from math import comb, factorial
import itertools
import sympy as sp

QS = sp.symbols("q0:4")
U = sp.Symbol("u")
LOG = {1: sp.Symbol("log2"), 2: sp.Symbol("log3_2"), 3: sp.Symbol("log4_3"), 4: sp.Symbol("log5_4")}


def F_param(x, exps, m):
    """F(x) for the free exponents `exps` (a tuple), returns (number, coefficient of log) -- log only if divergent"""
    nf = len(exps)
    X = sp.Integer(x + nf)
    val, logc = sp.Integer(0), sp.Integer(0)
    for a in itertools.product(*[range(e + 1) for e in exps]):
        A = sum(a)
        pref = sp.Integer(1)
        for e, ae in zip(exps, a):
            pref *= comb(e, ae) * factorial(ae)
        nu = m - A - nf
        if nu > 0:
            val += pref * sp.Rational(factorial(nu - 1), factorial(m - 1)) * X ** (-nu)
        elif nu == 0:
            logc += pref / sp.Integer(factorial(m - 1))       # Gamma(eta) X^{-eta}: -log X  per unit
        else:
            raise ValueError("divergent parameter integral")
    return val, logc


def placement(exps_all, c, m):
    """exps_all: exponents of tau_1..tau_E (tau_1 never has a power); marked edge c (1-based).
    returns (rational, coefficient of LOG[n_f])"""
    E = len(exps_all)
    free = tuple(e for k, e in enumerate(exps_all, start=1) if k != c)
    nf = E - 1
    if exps_all[c - 1] == 0:
        v1, l1 = F_param(1, free, m)
        v0, l0 = F_param(0, free, m)
        # divergent pieces: Gamma(eta)[X1^{-eta} - X0^{-eta}] -> -(log X1 - log X0)
        return sp.nsimplify(v1 - v0), -l1 if l1 == l0 else None
    v1, l1 = F_param(1, free, m)
    assert l1 == 0
    return v1, sp.Integer(0)


def integrand(alpha, shifts, shift):
    """polynomial in tau_2..tau_E and u, for q^alpha; shifts = list of E 4-vectors (sympy), shifts[0] = 0"""
    E = len(shifts)
    tau = sp.symbols(f"tau1:{E + 1}")
    beta = [sum(tau[e] * shifts[e][mu] for e in range(E)) for mu in range(4)]
    gamma = sum(tau[e] * sum(x ** 2 for x in shifts[e]) for e in range(E))
    beta2 = sp.expand(sum(x ** 2 for x in beta))
    expr = sp.expand(sp.prod([(QS[mu] + U * beta[mu]) ** alpha[mu] for mu in range(4)]))
    total = sp.Integer(0)
    for mon, cf in sp.Poly(expr, *QS).terms():
        if any(e % 2 for e in mon):
            continue
        n = sum(mon) // 2
        j = n + shift
        if j < 0:
            continue
        wick = sp.prod([sp.factorial2(e - 1) for e in mon if e > 0]) * (U / 2) ** n
        total += cf * wick * (beta2 * U - gamma) ** j / sp.factorial(j)
    return sp.expand(total * U ** 2), tau


def local_parts(alpha, shifts, divergent=False):
    """{marked edge c: sympy number (rational + LOG coefficient)} -- scale-invariant part, or the 1/eps coefficient"""
    E = len(shifts)
    assert all(x == 0 for x in shifts[0])
    expr, tau = integrand(alpha, shifts, (2 - E) if divergent else (3 - E))
    out = {c: sp.Integer(0) for c in range(1, E + 1)}
    if expr == 0:
        return out
    gens = list(tau[1:]) + [U]
    for mon, cf in sp.Poly(expr, *gens).terms():
        exps = (0,) + tuple(mon[:-1])
        m = mon[-1]
        want = m - E + (0 if divergent else 1)
        assert sum(exps) == want, ("not homogeneous", exps, m)
        for c in range(1, E + 1):
            r, lg = placement(exps, c, m)
            assert lg is not None
            out[c] += cf * (r + lg * LOG[E - 1])
    return {c: sp.expand(v) for c, v in out.items()}


def main():
    """E = 3 against stage12/integrals.py on random monomials and numeric external momenta"""
    import sys, random
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage12"))
    import integrals as IN
    random.seed(3)
    b = [sp.Rational(random.randint(-9, 9), random.randint(1, 7)) for _ in range(4)]
    c = [sp.Rational(random.randint(-9, 9), random.randint(1, 7)) for _ in range(4)]
    sub = dict(zip(IN.BS, b)); sub.update(dict(zip(IN.CS, c)))
    shifts = [[0, 0, 0, 0], b, [x + y for x, y in zip(b, c)]]
    ok = True
    for alpha in [(0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (2, 0, 0, 0), (2, 1, 0, 1), (1, 1, 1, 1), (3, 0, 1, 0), (2, 2, 0, 0)]:
        mine = local_parts(alpha, shifts)
        ref = IN.local_parts(alpha)
        for k in (1, 2, 3):
            r, l = ref[k]
            want = sp.expand(sp.sympify(r).subs(sub) + sp.sympify(l).subs(sub) * LOG[2])
            good = sp.expand(mine[k] - want) == 0
            ok &= good
            if not good:
                print("MISMATCH", alpha, k, mine[k], want)
        dm = local_parts(alpha, shifts, divergent=True)
        dref = IN.divergent_parts(alpha)
        for k in (1, 2, 3):
            good = sp.expand(dm[k] - sp.sympify(dref[k]).subs(sub)) == 0
            ok &= good
            if not good:
                print("DIV MISMATCH", alpha, k, dm[k], dref[k])
    print("E = 3 agrees with stage12 (local parts and 1/eps parts):", ok)


if __name__ == "__main__":
    main()
