"""Exact graded polynomial checks. Run with Python 3 and SymPy, without -O."""

from itertools import product
from sympy import I, sqrt, expand, symbols, sympify, diff

r = sqrt(2)
sp_half = sympify("1/2")


class P:
    """Commuting coefficients and a sparse ordered exterior algebra."""

    def __init__(self, x=0):
        if isinstance(x, P):
            self.d = x.d
        elif isinstance(x, dict):
            self.d = {k: expand(v) for k, v in x.items() if expand(v) != 0}
        else:
            self.d = {(): sympify(x)} if x != 0 else {}

    def __add__(self, y):
        z = self.d.copy()
        for k, v in P(y).d.items():
            z[k] = z.get(k, 0) + v
        return P(z)

    __radd__ = __add__

    def __neg__(self):
        return P({w: -v for w, v in self.d.items()})

    def __sub__(self, y):
        return self + (-P(y))

    def __rsub__(self, y):
        return P(y) + (-self)

    def __mul__(self, y):
        z = {}
        for a, x in self.d.items():
            for b, t in P(y).d.items():
                if set(a).intersection(b):
                    continue
                k = tuple(sorted(a + b))
                z[k] = z.get(k, 0) + (-1) ** sum(i > j for i in a for j in b) * x * t
        return P(z)

    __rmul__ = __mul__

    def deriv(self, gen, right=False):
        if not isinstance(gen, str):
            return P({k: diff(v, gen) for k, v in self.d.items()})
        z = {}
        for k, v in self.d.items():
            if gen in k:
                j = k.index(gen)
                z[k[:j] + k[j + 1 :]] = v * (-1) ** (len(k) - 1 - j if right else j)
        return P(z)

    def subst(self, rule):
        # Simultaneous substitution including Grassmann-valued shifts of even coordinates.
        if not rule:
            return self
        out = P()
        for k, v in self.d.items():
            for term in expand(v).as_ordered_terms():
                factors = term.as_powers_dict()
                x = P(1)
                for base, power in factors.items():
                    if base in rule:
                        for _ in range(int(power)):
                            x = x * rule[base]
                    else:
                        x = x * base**power
                for name in k:
                    x = x * rule.get(name, odd(name))
                out = out + x
        return out


def odd(name):
    return P({(name,): 1})


def eq(x, y=0):
    val = P(x) - y
    assert not val.d, val.d


def bracket(A, B, coords):
    A, B = P(A), P(B)
    return sum(
        (
            A.deriv(p, True) * B.deriv(q) - A.deriv(q, True) * B.deriv(p)
            for q, p in coords
        ),
        P(),
    )


def master_and_shear():
    # A neutral chiral multiplet, at zero ordinary momentum, with arbitrary quadratic and cubic W.
    phi, F, bF, m, y, ppd, pmd = symbols("phi F bF m y ppd pmd")
    pp, pm = odd("pp"), odd("pm")
    coords = [(phi, "phid"), ("pp", ppd), ("pm", pmd), (F, "Fd"), (bF, "bFd")]
    Wp = m * phi + y * phi**2 / 2
    Wpp = diff(Wp, phi)
    density = -bF * F - F * Wp - Wpp * pp * pm
    Psi = -I / r * pp * (bF + Wp)
    old = I * r * pm * odd("phid") + I * r * F * ppd
    new = -I * r * pm * odd("phid") + I * r * F * ppd
    eq(bracket(density + old, density + old, coords), -4 * I * r * F * Wpp * pm)
    eq(bracket(density + new, density + new, coords))
    eq(density + bracket(density + old, Psi, coords), -2 * Wpp * pp * pm)
    eq(density + bracket(density + new, Psi, coords))
    eq(bracket(bracket(density + new, Psi, coords), Psi, coords))

    def coord(q):
        return odd(q) if isinstance(q, str) else P(q)

    rule = {p: coord(p) + Psi.deriv(q) for q, p in coords}
    basis = [coord(x) for pair in coords for x in pair]
    for A, B in product(basis, repeat=2):
        eq(bracket(A.subst(rule), B.subst(rule), coords), bracket(A, B, coords))
    for B in [new, old]:
        eq((density + B).subst(rule), density + B + bracket(density + B, Psi, coords))
        eq(
            bracket((density + B).subst(rule), (density + B).subst(rule), coords),
            bracket(density + B, density + B, coords).subst(rule),
        )
    print(
        "Neutral W: 100 coordinate brackets; exact shear; master defect and its transport"
    )


def triangular():
    # Nonlinear terms in D' and F', with derivatives encoded by a constant linear map.
    D, F, V, ld, pd, cd, g, k, z = symbols("D F V ld pd cd g k z")
    c, lp, p = map(odd, ["c", "lp", "p"])
    dd, fd, vd = map(odd, ["dd", "fd", "vd"])
    coords = [("c", cd), ("lp", ld), ("p", pd), (D, "dd"), (F, "fd"), (V, "vd")]
    old = [
        P(v)
        for pair in [(c, cd), (lp, ld), (p, pd), (D, dd), (F, fd), (V, vd)]
        for v in pair
    ]
    # The new momenta are obtained by delta X p_old = delta Y p_new.
    new = [
        c,
        cd + g * lp * dd + g / r * p * fd,
        lp,
        ld - g * c * dd,
        p,
        pd - g / r * c * fd,
        P(D) - g * c * lp - I * (k * V + z * V**2),
        dd,
        P(F) - g / r * c * p,
        fd,
        V,
        vd + I * (k + 2 * z * V) * dd,
    ]
    for j, k in product(range(len(new)), repeat=2):
        eq(bracket(new[j], new[k], coords), bracket(old[j], old[k], coords))
    print("Nonlinear cotangent lift: 144 ordered coordinate brackets")


def component_cancellation():
    # Covariant integration by parts already performed. U,V denote the two covariant
    # divergences of a dotted field. Coefficients of t_A and kappa_AB are tested separately.
    F, bF, D, fpp, fpm, fmm, phi, bphi, g, kin, Wp, Wpp = symbols(
        "F bF D fpp fpm fmm phi bphi g kin Wp Wpp"
    )
    lp, lm, pp, pm, up, um, vp, vm, bp, bm, ap, am = map(
        odd, "lp lm pp pm up um vp vm bp bm ap am".split()
    )
    # Covariant Q of nabla_+ barpsi = sqrt(2) nabla_+ nabla_- barphi
    #                                  - 2 i g barlambda_dot barpsi^dot.
    Lvec = (fpp * fmm - fpm**2 - D**2) / 2 + I * up * lm - I * um * lp
    Qvec = (
        I / 2 * (-2 * up * lm + I * fpp * fmm)
        - (-2 * I * um * lp + (D + I * fpm) * (-D + I * fpm)) * sp_half
    )
    eq(Lvec + Qvec)
    Lmat = (
        kin
        - I * (vm * pp - vp * pm)
        - bF * F
        + g * D * bphi * phi
        + I * r * g * bphi * (lm * pp - lp * pm)
        - I * r * g * phi * (bp * am - bm * ap)
    )
    Qmat = (
        I * pm * vp
        - kin
        - I * g * fpm * bphi * phi
        + I * r * g * phi * (ap * bm - am * bp)
    )
    Qmat += g * bphi * (-I * r * pm * lp + phi * (-D + I * fpm)) - I / r * (
        (-r * vm + 2 * g * lm * bphi) * pp + bF * I * r * F
    )
    eq(Lmat + Qmat)
    eq(-F * Wp - Wpp * pp * pm - I / r * (I * r * F * Wp - pp * (-I * r * pm) * Wpp))
    print(
        "Twisting functional: vector modulo Pontryagin, both Yukawa orders, matter, W"
    )


def assembly():
    # dx^{dot+}, dx^{dot-} precede component generators in canonical order.
    x, y = odd("!x"), odd("!y")

    def top(z):
        return P({k[2:]: -8 * v for k, v in P(z).d.items() if k[:2] == ("!x", "!y")})

    def lower(a, b):
        return -y * a + x * b

    def deriv(a, b):
        return -(x * a + y * b) * sp_half

    c, lam, vd1, vd2 = map(odd, ["c", "lm", "v1d", "v2d"])
    v1, v2, ld, cd, g = symbols("v1 v2 ld cd g")
    C = c + deriv(v1, v2) - I / 4 * x * y * lam
    dc1, dc2 = odd("dc1"), odd("dc2")
    dv12, dv21 = symbols("dv12 dv21")
    dC = deriv(dc1, dc2) + (dv12 - dv21) * x * y * sympify("1/4")
    ghost_grad = -dc1 * vd1 - dc2 * vd2
    vec_curv = I * (dv12 - dv21) * ld

    def B(sign):
        return (
            -I / 2 * ld
            + sign * sympify("1/4") * lower(vd1, vd2)
            - sympify("1/8") * x * y * cd
        )

    eq(top(B(-1) * dC), ghost_grad + vec_curv)
    eq(top(B(1) * dC) - top(B(-1) * dC), -2 * ghost_grad)
    d, n = odd("d"), odd("n")
    w1, w2 = symbols("w1 w2")
    C2 = d + deriv(w1, w2) - I / 4 * x * y * n
    gv = g * ((c * w1 - d * v1) * vd1 + (c * w2 - d * v2) * vd2)
    other = g * (c * d * cd + (c * n - d * lam) * ld + I * (v1 * w2 - v2 * w1) * ld)
    eq(top(g / 2 * B(-1) * (C * C2 - C2 * C)), gv + other)
    eq(top(g * B(1) * C * C2) - top(g * B(-1) * C * C2), -2 * gv)
    # Antichiral entries in a single ordered colour channel (the symmetric W jet is polarized).
    h, bF, bd1, bd2, h1, h2, W1, W2 = symbols("h bF bd1 bd2 h1 h2 W1 W2")
    a, b, bd, hd = map(odd, ["a", "b", "bd", "hd"])
    gam = h + (x * a + y * b) * (1 / (2 * r)) + x * y * bF * sympify("1/8")
    bet = -bd - 1 / (2 * r) * lower(bd1, bd2) - sympify("1/8") * x * y * hd
    da, db = odd("da"), odd("db")
    dgam = deriv(h1, h2) - 1 / (4 * r) * x * y * (da - db)
    eq(top(dgam * bet), r * (h1 * bd1 + h2 * bd2) - r * (da - db) * bd)
    eq(
        top(I * g * C * gam * bet),
        I * g * c * (h * hd + a * bd1 + b * bd2 + bF * bd)
        + I * r * g * h * (v1 * bd1 + v2 * bd2)
        - I * r * g * (v1 * b - v2 * a) * bd
        + 2 * g * lam * h * bd,
    )
    W = W1 * (gam - h) + W2 / 2 * (gam - h) * (gam - h)
    eq(top(W), -bF * W1 + W2 * a * b)
    eq(top(-W) - top(W), 2 * bF * W1 - 2 * W2 * a * b)
    print(
        "Exterior product: both BF channels, both matter channels, barW; printed signs as negative controls"
    )


def transported_graph():
    # Ordered t_A component. Old anti-matter source as in Paper I minus Paper III.
    g, phi, h, lmd, field = symbols("g phi h lmd field")
    lm, bfd, lp = map(odd, ["lm", "bfd", "lp"])
    difference = -2 * (1 + I) * g * h * lm * bfd
    eq(
        bracket(difference, field + 2 * I * lmd, [("lm", lmd)]),
        4 * (1 - I) * g * h * bfd,
    )
    eq((-g * h * phi * lp).deriv(h), -g * phi * lp)
    # Polarize C_ABC in three distinct directions, including the inverse substitution for D.
    from sympy import LeviCivita

    ghost = [odd(f"c{j}") for j in range(3)]
    lam = [odd(f"l{j}") for j in range(3)]
    Dp = symbols("D0:3")
    f = symbols("f0:3")
    base = P()
    for a in range(3):
        orig = P(Dp[a] + I * f[a]) + g * sum(
            (
                LeviCivita(a, b, c) * ghost[b] * lam[c]
                for b, c in product(range(3), repeat=2)
            ),
            P(),
        )
        base += (orig + I * f[a]) * lam[a] * sp_half
    for a in range(3):
        expected = (
            g
            * sp_half
            * sum(
                (
                    LeviCivita(a, b, c) * lam[b] * lam[c]
                    for b, c in product(range(3), repeat=2)
                ),
                P(),
            )
        )
        eq(base.deriv(f"c{a}"), expected)
        eq(base.deriv(f[a]), I * lam[a])
    print(
        "Transported gauge: ghost and matter sources, curvature derivative, literal matter difference"
    )


if __name__ == "__main__":
    master_and_shear()
    triangular()
    component_cancellation()
    assembly()
    transported_graph()
