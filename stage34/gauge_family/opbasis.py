#!/usr/bin/env python3
"""Express engine polynomials on the two output legs (p1, p2) in a basis of named local two-field operators.

Operators are written with holomorphic spinor components: V_{+adot} = sum_mu (sigma^mu)_{+adot} V_mu,
d_{+adot} = i sum_mu (sigma^mu)_{+adot} k_mu on a leg of momentum k (engine letter convention), lambdabar_adot are the
engine fields bar_lambda_dot+/-, and X_adot Y^adot = X_{+.} Y_{-.} - X_{-.} Y_{+.} (eps^{+.-.} = +1).  Every basis
operator is taken with both attachments (first field at p1 and at p2), as the engine's traced operators."""
import itertools
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, MC, Exact

NAMES = E.NAMES


def gen(md, name, mode):
    return md.idx[mode] * E.NP + NAMES.index(name)


def mono(md, items, coef):
    """items: list of (name, mode); returns polynomial coef * product (in the given order)"""
    S = md.S
    acc = {(): Exact.const(1)}
    for name, mode in items:
        acc = S.mul(acc, {(gen(md, name, mode),): Exact.const(1)})
    return S.scale(Exact.const(coef), acc)


def dplus(md, mode, adot):
    return sp.expand(sum(sp.I * MC.SIG[mu][0, adot] * md.momS[mode][mu] for mu in range(4)))


def Vplus(adot):
    """list of (field name, coefficient) for V_{+adot}"""
    return [(f"V{mu}", MC.SIG[mu][0, adot]) for mu in range(4) if MC.SIG[mu][0, adot] != 0]


def contract(md, A, B, m1, m2, eta=False):
    """sum_adot A_adot(m1) B^adot(m2) with A, B functions adot -> list of (name, coef(mode))"""
    S = md.S
    out = {}
    for adot, sign, bdot in ((0, 1, 1), (1, -1, 0)):
        for na, ca in A(adot, m1):
            for nb, cb in B(bdot, m2):
                items = [(na, m1), (nb, m2)]
                p = mono(md, items, sign * ca * cb)
                if eta:
                    p = S.mul({(md.eta,): Exact.const(1)}, p)
                out = S.add(out, p)
    return out


def sym2(md, A, B, eta=False):
    S = md.S
    return S.clean(S.add(contract(md, A, B, "p1", "p2", eta), contract(md, A, B, "p2", "p1", eta)))


def fit(md, target, basis):
    """solve target = sum x_k basis_k (x_k free of momenta); returns ({name: x}, residual polynomial)"""
    S = md.S
    xs = sp.symbols(f"x0:{len(basis)}")
    mons = set(target)
    for _, B in basis:
        mons |= set(B)
    eqs = []
    mom = list(E.BSYM) + list(E.CSYM)
    for m in mons:
        expr = -(target[m].sym() if m in target else 0)
        for x, (_, B) in zip(xs, basis):
            if m in B:
                expr += x * B[m].sym()
        expr = sp.expand(expr)
        if expr == 0:
            continue
        for _, c in sp.Poly(expr, *mom).terms():
            eqs.append(c)
    sol = sp.solve(eqs, xs, dict=True)
    if not sol:
        return None, target
    sol = sol[0]
    free = {x: 0 for x in xs if x not in sol}
    vals = {name: sp.factor(sp.sympify(sol.get(x, 0)).subs(free)) for x, (name, _) in zip(xs, basis)}
    approx = {}
    for (name, B) in basis:
        approx = S.add(approx, S.scale(Exact.const(sp.expand(vals[name].subs({x: 0 for x in xs}))), B))
    resid = S.clean(S.sub(target, approx))
    return vals, resid


def swap(md, poly):
    """exchange the two output legs p1 <-> p2 (and their momenta b <-> c)"""
    mp = {m: m for m in md.modes}
    mp.update({"p1": "p2", "p2": "p1", "-p1": "-p2", "-p2": "-p1"})
    sub = {b: c for b, c in zip(E.BSYM, E.CSYM)}
    sub.update({c: b for b, c in zip(E.BSYM, E.CSYM)})
    return E.substitute(md, poly, mp, sub)


def symmetrize(md, poly):
    S = md.S
    return S.clean(S.scale(Exact.const(sp.Rational(1, 2)), S.add(poly, swap(md, poly))))
