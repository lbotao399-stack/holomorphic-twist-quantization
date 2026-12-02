#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- covariant rendering of two-site outputs in the bispinor notation of Chapter 5.

A two-site object (colour key, Z1, Z2) -> poly(p1, p2) [rat, log2, log3] is rewritten letter by letter in bispinor
components (V_mu = -1/2 sigmabar_mu^{adot a} V_{a adot}, V^{mu dd} = sigma^mu_{a adot} V^{dd a adot}, p_mu =
(i/2) sigmabar_mu^{adot a} p_{a adot}) and fitted exactly onto SU(2)_- invariant structures: products of letter
components and momenta p_{site, a adot} (undotted index fixed: + or -) with all dotted indices contracted by
X_adot Y^adot (eps^{+-} = +1, lower-upper).  Output: LaTeX-ready strings such as
  (d_{+a} c)|1 (lambdabar^a)|2   or   V_{+a}|1 (d_+^a c)|2 .
"""
import sys, itertools
from pathlib import Path
import sympy as sp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_core import SIG, SIGBAR, EPS_UP, EPS_DN, SPIN

LOGL = sp.Symbol("L")


# letter -> list of (bispinor-letter name, dotted index position or None, undotted label, coefficient)
def letter_components(z):
    """express a component letter as a sum over bispinor component letters: returns list of (coef, (base, adot or None))"""
    if len(z) == 2 and z[0] == "V":
        mu = int(z[1])
        out = []
        for ad in range(2):
            for a in range(2):
                c = SIGBAR[mu][ad][a].sym() * sp.Rational(-1, 2)
                if c != 0:
                    out.append((c, (f"V{SPIN[a]}", ad, "dn")))
        return out
    if len(z) == 3 and z[0] == "V" and z[2] == "d":
        mu = int(z[1])
        out = []
        for ad in range(2):
            for a in range(2):
                c = SIG[mu][a][ad].sym()
                if c != 0:
                    out.append((c, (f"Vdd{SPIN[a]}", ad, "up")))
        return out
    for base, pos in (("lb", "dn"), ("psib", "dn")):
        if z in (f"{base}+", f"{base}-"):
            return [(1, (base, SPIN.index(z[-1]), pos))]
        if z in (f"{base}+d", f"{base}-d"):
            return [(1, (base + "dd", SPIN.index(z[-2]), "up"))]
    return [(1, (z, None, None))]


PSYM = {(s, a, ad): sp.Symbol(f"P{s}_{a}{ad}") for s in (1, 2) for a in range(2) for ad in range(2)}


def p_from_vector(site, mu):
    """p_mu = (i/2) sigmabar_mu^{adot a} p_{a adot}"""
    return sum(sp.I / 2 * SIGBAR[mu][ad][a].sym() * PSYM[(site, a, ad)] for ad in range(2) for a in range(2))


def comp_symbol(site, base, ad, pos):
    nm = f"Z{site}_{base}" + ("" if ad is None else f"_{pos}{ad}")
    return sp.Symbol(nm)


def to_components(A):
    """two-site object -> dict colour key -> sympy expression in component symbols (bilinear) and P symbols"""
    out = {}
    for (ck, z1, z2), trip in A.items():
        coef = 0
        for part, w in zip(trip, (1, sp.Symbol("log2"), sp.Symbol("log3"))):
            for e, c in part.items():
                term = c.sym() * w
                for v in range(4, 12):
                    if e[v]:
                        site = 1 if v < 8 else 2
                        term *= p_from_vector(site, (v - 4) % 4) ** e[v]
                if e[12]:
                    term *= sp.Symbol("s") ** e[12]
                coef += term
        coef = sp.expand(coef)
        if coef == 0:
            continue
        expr = 0
        for c1, (b1, ad1, pos1) in letter_components(z1):
            for c2, (b2, ad2, pos2) in letter_components(z2):
                expr += c1 * c2 * comp_symbol(1, b1, ad1, pos1) * comp_symbol(2, b2, ad2, pos2)
        out[ck] = sp.expand(out.get(ck, 0) + coef * expr)
    return out


def candidates(expr):
    """generate SU(2)_- invariant structures matching the letter/momentum content of expr"""
    # collect (site1 base, pos, has dot), (site2 ...), momentum degree pattern
    syms = expr.free_symbols
    Z1 = {s for s in syms if s.name.startswith("Z1_")}
    Z2 = {s for s in syms if s.name.startswith("Z2_")}
    bases1 = {(s.name.split("_")[1], s.name.split("_")[2][:2] if len(s.name.split("_")) > 2 else None) for s in Z1}
    bases2 = {(s.name.split("_")[1], s.name.split("_")[2][:2] if len(s.name.split("_")) > 2 else None) for s in Z2}
    poly = sp.Poly(expr, *sorted(PSYM.values(), key=str))
    degs = {}
    for mon, _ in poly.terms():
        d = [0, 0, 0, 0]       # (site1 +, site1 -, site2 +, site2 -) undotted counts
        for (s, a, ad), sym in PSYM.items():
            pass
        mm = dict(zip(sorted(PSYM.values(), key=str), mon))
        for (s, a, ad), sym in PSYM.items():
            d[(s - 1) * 2 + a] += mm[sym]
        degs[tuple(d)] = True
    cands = []
    for (b1, p1), (b2, p2) in itertools.product(bases1, bases2):
        for d in degs:
            slots = []          # (kind, site, a, pos) for dotted slots: letters and momenta
            mom = []
            for idx, n in enumerate(d):
                site, a = idx // 2 + 1, idx % 2
                for _ in range(n):
                    mom.append((site, a))
            letter_slots = []
            if p1 is not None:
                letter_slots.append(("L1", b1, p1[:2]))
            if p2 is not None:
                letter_slots.append(("L2", b2, p2[:2]))
            nslots = len(mom) + len(letter_slots)
            if nslots % 2:
                continue
            allslots = [("M", m) for m in mom] + [("L", l) for l in letter_slots]
            for pairing in _pairings(list(range(nslots))):
                cands.append((b1, p1, b2, p2, tuple(mom), allslots, pairing))
    return cands


def _pairings(idx):
    if not idx:
        yield []
        return
    a = idx[0]
    for i in range(1, len(idx)):
        b = idx[i]
        rest = idx[1:i] + idx[i + 1:]
        for pr in _pairings(rest):
            yield [(a, b)] + pr


def cand_expr(c):
    b1, p1, b2, p2, mom, allslots, pairing = c
    n = len(allslots)
    tot = 0
    for dots in itertools.product(range(2), repeat=n):
        # each pair (i, j): contract X_{adot} Y^{adot}: X lower index dot_i, Y upper index = eps^{dot_j e} Y_e
        # implement as eps^{dot_i dot_j} acting on lower-index components: X_{a} Y^{a} = eps^{a b} X_a Y_b ... with
        # X_a Y^a = X_a eps^{a b} Y_b  -> weight EPS_UP[dot_i][dot_j] on lower components
        w = 1
        for (i, j) in pairing:
            w *= EPS_UP[dots[i]][dots[j]].sym()
            if w == 0:
                break
        if w == 0:
            continue
        term = w
        for k, (kind, data) in enumerate(allslots):
            if kind == "M":
                site, a = data
                term *= PSYM[(site, a, dots[k])]
        # letters: lower-index components; for 'up' letters convert X^{ad} = eps^{ad bd} X_bd i.e. we need the
        # lower component X_d = eps_{d e} X^e
        l1 = comp_letter(1, b1, p1, dots, allslots)
        l2 = comp_letter(2, b2, p2, dots, allslots)
        tot += term * l1 * l2
    return sp.expand(tot)


def comp_letter(site, base, pos, dots, allslots):
    if pos is None:
        return comp_symbol(site, base, None, None)
    k = next(i for i, (kind, data) in enumerate(allslots) if kind == "L" and data[0] == f"L{site}")
    d = dots[k]
    if pos == "dn":
        return comp_symbol(site, base, d, "dn")
    # upper-index letter: lower component X_d = eps_{d e} X^e
    return sum(EPS_DN[d][e].sym() * comp_symbol(site, base, e, "up") for e in range(2))


def describe(c):
    b1, p1, b2, p2, mom, allslots, pairing = c
    names = []
    idx_names = "abcdefgh"
    lab = {}
    for n, (i, j) in enumerate(pairing):
        lab[i] = (idx_names[n], "dn")
        lab[j] = (idx_names[n], "up")
    parts = {1: [], 2: []}
    for k, (kind, data) in enumerate(allslots):
        nm, ud = lab[k]
        if kind == "M":
            site, a = data
            parts[site].append(f"d_{{{'+-'[a]}{nm}}}" if ud == "dn" else f"d_{'+-'[a]}^{{{nm}}}")
    def letname(site, base, pos):
        if pos is None:
            return base
        k = next(i for i, (kind, data) in enumerate(allslots) if kind == "L" and data[0] == f"L{site}")
        nm, ud = lab[k]
        return f"{base}_{{{nm}}}" if ud == "dn" else f"{base}^{{{nm}}}"
    s1 = "".join(parts[1]) + " " + letname(1, b1, p1)
    s2 = "".join(parts[2]) + " " + letname(2, b2, p2)
    return f"({s1.strip()})|1 ({s2.strip()})|2"


def fit(expr):
    """exact fit expr = sum_i x_i cand_i; returns list of (coef, description) or None"""
    cands = candidates(expr)
    exprs = [cand_expr(c) for c in cands]
    keep = [(c, e) for c, e in zip(cands, exprs) if e != 0]
    if not keep:
        return None
    gens = sorted(expr.free_symbols | set().union(*[e.free_symbols for _, e in keep]), key=str)
    lin_gens = [g for g in gens if g.name.startswith(("Z", "P"))]
    def coeffs(e):
        return dict(sp.Poly(e, *lin_gens).terms())
    target = coeffs(expr)
    basis = [coeffs(e) for _, e in keep]
    monos = sorted(set(target) | set().union(*[set(b) for b in basis]))
    M = sp.Matrix([[b.get(m, 0) for b in basis] for m in monos])
    rhs = sp.Matrix([target.get(m, 0) for m in monos])
    # independent columns
    _, piv = M.rref()
    Mi = M[:, list(piv)]
    sol = Mi.solve_least_squares(rhs) if Mi.shape[0] > Mi.shape[1] else Mi.LUsolve(rhs)
    sol = sp.simplify(sol)
    if sp.simplify(Mi * sol - rhs) != sp.zeros(*rhs.shape):
        return None
    out = []
    for k, i in enumerate(piv):
        cf = sp.nsimplify(sp.simplify(sol[k]).subs({sp.Symbol("log3"): sp.Symbol("log3")}))
        cf = sp.simplify(cf)
        if cf != 0:
            # express log3 - log2 combos via L
            cf = sp.expand(cf)
            l3 = cf.coeff(sp.Symbol("log3"))
            l2 = cf.coeff(sp.Symbol("log2"))
            if sp.simplify(l2 + l3) == 0:
                cf = sp.expand(cf - l3 * sp.Symbol("log3") - l2 * sp.Symbol("log2") + l3 * LOGL)
            out.append((str(sp.factor(cf)), describe(keep[i][0])))
    return out


def render(A):
    res = []
    for ck, expr in to_components(A).items():
        colour = " ".join(f"{f[0]}[{','.join(f[1:])}]" for f in ck)
        f = fit(expr)
        res.append({"colour": colour, "terms": f if f is not None else "fit failed", "n_components": len(sp.Add.make_args(expr))})
    return res
