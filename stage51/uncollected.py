"""Expand the covariant action before taking arity or moving a field around a trace.

Run in its own interpreter. Both chiral SUSY-ghost components, both potential
couplings and three four-momenta are independent polynomial variables.
"""
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage6"))
import ring

ring.NV += 4
ring.BASE = tuple(ring.BASE) + sp.symbols("y yb xi1 xi2")
flavours = int(sys.argv[1])
assert flavours in (1, 3)
sys.path.insert(0, str(ROOT / ("stage12" if flavours == 1 else "stage21")))
import phys as p
from sym import II, SIG, SIGB, SIG2, EPS, bracket, gauge_fix
from color import comm, trace, gq
from ring import Poly

y, yb, xi1, xi2 = (Poly.var(i) for i in range(12, 16))


def action(md, xi):
    field = md.field
    dual = lambda k: field(md.nf + k)
    V = [field(j) for j in range(4)]
    lam, lamb = [[field(k), field(k+1)] for k in (4, 6)]
    D, c, cp, B = map(field, range(8, 12))
    cov = lambda mu, x: x.d(mu) + comm(V[mu], x)
    curv = lambda mu, nu: V[nu].d(mu) - V[mu].d(nu) + comm(V[mu], V[nu])
    fields = []
    add = fields.append

    def kinetic(x, xb):
        for mu, i, j, k in product(range(4), range(2), range(2), range(2)):
            if EPS[i][j] and SIGB[mu][j][k]:
                add((II * EPS[i][j] * SIGB[mu][j][k]) * (xb[i] * cov(mu, x[k])))

    for mu, nu in product(range(4), repeat=2):
        curvature = curv(mu, nu)
        add(Fr(1, 4) * (curvature * curvature))
        for i, j in product(range(2), repeat=2):
            if SIG2[mu][nu][i][j]:
                add((-II * SIG2[mu][nu][i][j] * xi[j]) * (dual(4+i) * curvature))
    kinetic(lam, lamb)
    add(Fr(-1, 2) * (D * D))
    for mu in range(4):
        add(dual(mu) * cov(mu, c))
        for i, j, k in product(range(2), repeat=3):
            if EPS[i][j] and SIG[mu][j][k]:
                a = xi[i] * EPS[i][j] * SIG[mu][j][k]
                add(a * (dual(mu) * lamb[k]))
                add((II * a) * (dual(8) * cov(mu, lamb[k])))
    for i in range(2):
        add(xi[i] * (dual(4+i) * D))
    add(Fr(1, 2) * (dual(9) * comm(c, c)))
    add(dual(10) * B)
    for j in [*range(4, 9), *range(12, md.nf)]:
        add(dual(j) * comm(field(j), c))

    for offset in range(12, md.nf, 8):
        phi, aux, phib, auxb = [field(offset+j) for j in (0, 3, 4, 7)]
        psi, psib = [[field(offset+k), field(offset+k+1)] for k in (1, 5)]
        add(auxb * aux)
        kinetic(psi, psib)
        add(-II * (D * comm(phib, phi)))
        for i in range(2):
            add(xi[i] * (dual(offset+1+i) * aux))
            for j in range(2):
                if EPS[i][j]:
                    a = EPS[i][j]
                    add((xi[i] * a) * (dual(offset) * psi[j]))
                    add((-II * xi[i] * a) * (dual(offset+7) * comm(lam[j], phib)))
                    add((II * a) * (phib * comm(lam[i], psi[j])))
                    add((2 * II * a) * (phi * comm(lamb[i], psib[j])))
        for mu in range(4):
            add(cov(mu, phib) * cov(mu, phi))
            for i, j in product(range(2), repeat=2):
                if SIGB[mu][i][j]:
                    a = II * SIGB[mu][i][j] * xi[j]
                    add(a * (dual(offset+5+i) * cov(mu, phib)))
                    for k in range(2):
                        if EPS[i][k]:
                            add((-a * EPS[i][k]) * (dual(offset+7) * cov(mu, psib[k])))

    # Unrotated words, even coefficients ±1 and odd generators t1,t2.
    # Extract -[t1 t2] from products with components (phi,t1 psi1,t2 psi2,-t1 t2 F).
    words = {(0, 0, 0): Fr(1, 3)} if flavours == 1 else {(0, 1, 2): 1, (0, 2, 1): -1}
    for start, coupling in [(12, y), (16, yb)]:
        for word, weight in words.items():
            for slots in product(range(4), repeat=3):
                if sum(slots) != 3 or slots[0] | slots[1] | slots[2] != 3:
                    continue
                seen, sign, term = 0, -1, None
                for j, s in zip(word, slots):
                    assert not seen & s
                    if s == 3:
                        sign *= -1
                    if seen & 2 and s & 1:
                        sign *= -1
                    if (seen.bit_count() * s.bit_count()) % 2:
                        sign *= -1
                    seen |= s
                    factor = field(start + 8*j + s)
                    term = factor if term is None else term * factor
                add((sign * weight * coupling) * term)

    full = md.S.add(*(trace(md.S, x) for x in fields))
    gauge = II * D
    for mu in range(4):
        gauge = gauge + V[mu].d(mu)
    return (*({m: v for m, v in full.items() if len(m) == n} for n in (2, 3, 4)),
            trace(md.S, cp * gauge))


def specialize(poly):
    # xi = (1,0) after preserving all momenta and both couplings in the comparison.
    out = {}
    for mon, cf in p.to_poly(poly).items():
        val = {}
        for powers, a in cf.t.items():
            if powers[-1] == 0:
                key = powers[:-2] + (0, 0)
                val[key] = val.get(key, gq(0)) + a
        if (b := Poly(val)):
            out[mon] = b
    return out


def size(poly):
    return len(poly), sum(len(v.t) for v in p.to_poly(poly).values())


def verify():
    direct, ok = p.solve_couplings()
    assert ok and (direct, ok) == p.cme_couplings()
    print("flavours", flavours, "collected coefficients", sum(map(len, direct.values())))
    md = p.SymModes(False)
    S = md.S
    tri = ["-k1", "k2", "p1"]
    md.active = tri + [md.negof[k] for k in tri]
    quadratic, cubic, _, psi = action(md, (xi1, xi2))
    assert not bracket(S, quadratic, quadratic)
    assert not bracket(S, quadratic, cubic)
    data = p.build(md)
    collected = p.total_cubic(S, data, direct, y, yb)
    assert not S.sub(psi, data["Psi"])
    assert not S.sub(specialize(quadratic), data["S2"])
    assert not S.sub(specialize(cubic), collected)
    fixed = gauge_fix(S, specialize(cubic), psi)
    assert not S.sub(fixed, gauge_fix(S, collected, data["Psi"]))
    print("three-point both orientations, field and scalar coefficients",
          size(quadratic), size(cubic), size(fixed))
    print("quadratic and cubic CME at free xi, independent y and yb: zero")
    control = bracket(S, data["S2"], data["G"]["phi [lamb,psib]"])
    assert control
    print("omit barred Yukawa, residual support", size(control))

    # The four external colours 1-0-3-2-1 have the two required diagonals.
    # Trace and momentum conservation select every planar channel exactly once.
    md.active = list(md.modes)
    quadratic, cubic, quartic, _ = action(md, (xi1, xi2))
    external = sorted(md.idx[k] for k in ("k1", "-k3", "-p2", "-p1"))
    def subset(poly, n):
        return {mon: cf for mon, cf in poly.items()
                if sum(g // md.n in external for g in mon) == n}
    def match(poly):
        return {mon: cf for mon, cf in poly.items() if sorted(g // md.n for g in mon) == external}
    fourth = match(quartic)
    intermediate = subset(cubic, 2)
    c33 = match(bracket(S, intermediate, intermediate))
    c24 = S.scale(2, match(bracket(S, quadratic, fourth)))
    assert c24 and c33 and not S.add(c33, c24)
    seagull = {m: v for m, v in fourth.items() if any(k % md.n >= 12 for k in m)}
    wrong = match(bracket(S, quadratic, seagull))
    assert wrong
    print("four-point field and scalar coefficients", size(fourth))
    print("quartic CME, cancelling supports", size(c33), size(c24))
    print("omit matter seagull, residual support", size(wrong))


if __name__ == "__main__":
    verify()
