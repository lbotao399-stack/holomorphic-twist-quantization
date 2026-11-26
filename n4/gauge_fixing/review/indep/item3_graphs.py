"""
Independent graph-level check of claim 3: one-loop graphs with internal ghost lines evaluated in the former theory
(vertex ([A,c],A^*), propagator c(x)A^*|_V, A^*|_V(x)c) and in the new theory (vertex ([A,c],A^*-d cbar),
propagator c(x)cbar, cbar(x)c), by an explicit Wick-contraction engine in momentum space with Koszul signs, then
explicit Schwinger-parameter evaluation (Gaussian loop integral done in closed form).  g = su(2), (X,Y)=delta,
[X,Y]^a = eps_abc X^b Y^c.  Propagator components (my own derivation, item1 M13/J3):
   old:  <c(q) A^*_m(-q)> = <A^*_m(q) c(-q)> = -i q_m S(q);   <A_m(q) A_n(-q)> = 2 delta_mn S(q)
   new:  <c(q) cbar(-q)> = -S(q),  <cbar(q) c(-q)> = +S(q);    <A_m(q) A_n(-q)> = 2 delta_mn S(q)
S(q) = int_eps^T e^{-t q^2} dt  (one Schwinger time per edge).  Fields are e^{iqx} modes, d -> i q.
Graphs:
  (A) ghost loop in the A-A two-point function (two cubic vertices);
  (B) two-letter operator O = int c^1 d^*A^{*2}|_V (fixed colour components) with one cubic vertex (bubble with one external A); the
      new-theory operator is O o j = int (c, d^*A^*|_V) - int (c, d^*d cbar);
  (C) ghost self-energy with one gluon and one ghost line; external legs c and A^* (old) / A^*, cbar (new):
      the new result must equal the old result composed with j (A^*_m(q) -> A^*_m(q) - i q_m cbar(q)).
"""
import itertools, json
import sympy as sp

I = sp.I
PAR = {'A': 0, 'c': 1, 'cb': 1, 'As': 1}
COL = range(3)


def eps(a, b, c):
    return sp.LeviCivita(a, b, c)


def mom(name):
    return tuple(sp.Symbol('%s_%d' % (name, m), real=True) for m in range(4))


def vneg(q):
    return tuple(-x for x in q)


class Leg:
    def __init__(self, kind, col, idx, q, tag):
        self.kind, self.col, self.idx, self.q, self.tag = kind, col, idx, q, tag

    def par(self):
        return PAR[self.kind]


def vertex(theory, tag):
    """terms of int([A,c], A^* [- d cbar]) : list of (coeff, [legs]) with legs in the order of the product."""
    qA, qc, qs = mom('qA' + tag), mom('qc' + tag), mom('qs' + tag)
    out = []
    for a, b, c in itertools.product(COL, COL, COL):
        e = eps(a, b, c)
        if e == 0:
            continue
        for m in range(4):
            out.append((e, [Leg('A', b, m, qA, tag + 'A'), Leg('c', c, None, qc, tag + 'c'), Leg('As', a, m, qs, tag + 's')]))
            if theory == 'new':
                # A^*_m -> A^*_m - d_m cbar :  - i qs_m cbar(qs)
                out.append((-I * qs[m] * e, [Leg('A', b, m, qA, tag + 'A'), Leg('c', c, None, qc, tag + 'c'), Leg('cb', a, None, qs, tag + 's')]))
    return out


def operator_O(theory, tag):
    """O = int (c, d^*A^*|_V) = sum_a c^a (-i q2_n) A^*a_n ;  new: O o j adds  c^a (-|q2|^2) cbar^a."""
    # colour components fixed (c^1, A^{*2}): a colour-singlet bilinear gives a vanishing bubble (tr ad = 0)
    q1, q2 = mom('o1' + tag), mom('o2' + tag)
    out = []
    a, b = 0, 1
    for n in range(4):
        out.append((-I * q2[n], [Leg('c', a, None, q1, tag + '1'), Leg('As', b, n, q2, tag + '2')]))
    if theory == 'new':
        out.append((-sum(x * x for x in q2), [Leg('c', a, None, q1, tag + '1'), Leg('cb', b, None, q2, tag + '2')]))
    return out


def prop(theory, l1, l2, tsym):
    """component of P in the order (l1, l2); returns (value, constraint q2 = -q1) or None; scalar factor exp(-t q^2)."""
    if l1.col != l2.col:
        return None
    q = l1.q
    S = sp.exp(-tsym * sum(x * x for x in q))
    k = (l1.kind, l2.kind)
    if k == ('A', 'A'):
        return (2 * S if l1.idx == l2.idx else 0)
    if theory == 'old':
        if k == ('c', 'As'):
            return -I * q[l2.idx] * S
        if k == ('As', 'c'):
            return -I * q[l1.idx] * S
    else:
        if k == ('c', 'cb'):
            return -S
        if k == ('cb', 'c'):
            return S
    return None


def contract_pairs(theory, terms1, terms2, npairs, allowed_kinds, tsyms):
    """sum over choices of npairs disjoint cross contractions (leg of term1, leg of term2), in a fixed order of the
    pairs; Koszul sign by moving the second leg next to the first in the concatenated product term1*term2."""
    results = []
    for c1, legs1 in terms1:
        for c2, legs2 in terms2:
            legs = legs1 + legs2
            n1 = len(legs1)
            idx1, idx2 = range(n1), range(n1, len(legs))
            for choice in itertools.permutations(idx1, npairs):
                for choice2 in itertools.permutations(idx2, npairs):
                    pairs = list(zip(choice, choice2))
                    if sorted(choice) != list(choice):      # each unordered set of pairs once
                        continue
                    if not all((legs[i].kind, legs[j].kind) in allowed_kinds for i, j in pairs):
                        continue
                    cur = list(range(len(legs)))
                    sign = 1
                    val = c1 * c2
                    subs = {}
                    ok = True
                    for (i, j), t in zip(pairs, tsyms):
                        pi, pj = cur.index(i), cur.index(j)
                        a, b = min(pi, pj), max(pi, pj)
                        first, second = (i, j) if pi < pj else (j, i)
                        # move the later factor next to the earlier one
                        between = sum(legs[cur[k]].par() for k in range(a + 1, b))
                        sign *= (-1) ** (legs[cur[b]].par() * between)
                        pv = prop(theory, legs[first], legs[second], t)
                        if pv is None or pv == 0:
                            ok = False
                            break
                        val *= pv
                        for x, y in zip(legs[second].q, vneg(legs[first].q)):
                            subs[x] = y
                        cur = [k for k in cur if k not in (i, j)]
                    if not ok:
                        continue
                    ext = tuple((legs[k].kind, legs[k].col, legs[k].idx, legs[k].tag) for k in cur)
                    results.append((sp.expand(sign * val), ext, subs))
    return results


def collect(results, extra_subs):
    out = {}
    for val, ext, subs in results:
        v = val.subs(subs).subs(extra_subs)
        out[ext] = sp.expand(out.get(ext, 0) + v)
    return {k: v for k, v in out.items() if v != 0}


RES = {}


def rec(k, v):
    RES[k] = str(v)
    print(k, ':', v, flush=True)


t1, t2 = sp.symbols('t1 t2', positive=True)
l = mom('l')
p = mom('p')

# ---------------- (A) ghost loop in <A A>
outA = {}
for th in ('old', 'new'):
    V1, V2 = vertex(th, 'X'), vertex(th, 'Y')
    kinds = {('c', 'As'), ('As', 'c')} if th == 'old' else {('c', 'cb'), ('cb', 'c')}
    res = contract_pairs(th, V1, V2, 2, kinds, (t1, t2))
    # loop momentum: qcX = l, qsX = -l - qAX, qAX = p
    qAX, qcX, qsX = mom('qAX'), mom('qcX'), mom('qsX')
    es = {}
    for m in range(4):
        es[qAX[m]] = p[m]
        es[qcX[m]] = l[m]
        es[qsX[m]] = -l[m] - p[m]
    outA[th] = collect(res, es)
rec('A1 ghost loop: same external structures old/new', set(outA['old']) == set(outA['new']))
rec('A2 ghost loop: integrands identical pointwise in (l, p, t1, t2)', all(sp.simplify(outA['old'][k] - outA['new'][k]) == 0 for k in outA['old']))
rec('A3 number of external (colour, index) structures', len(outA['old']))
# explicit Schwinger-parameter evaluation of one colour/index structure: Gaussian integral over l
key = sorted(outA['old'])[0]
rec('A4 structure evaluated', key)


def gauss_l(expr):
    """int d^4l/(2pi)^4 of expr, expr = poly(l) * exp(-t1 l^2 - t2 (l+p)^2) [exponent read off], closed form."""
    s = t1 + t2
    shift = {l[m]: sp.Symbol('u_%d' % m, real=True) - t2 * p[m] / s for m in range(4)}
    u = tuple(sp.Symbol('u_%d' % m, real=True) for m in range(4))
    pref = sp.exp(-t1 * t2 / s * sum(x * x for x in p))
    e2 = sp.expand(sp.simplify(expr * sp.exp(t1 * sum(x * x for x in l) + t2 * sum((x + y) ** 2 for x, y in zip(l, p)))))
    poly = sp.Poly(sp.expand(e2.subs(shift)), *u)
    tot = 0
    for monom, cf in poly.terms():
        v = cf
        for n in monom:
            if n % 2:
                v = 0
                break
            v *= sp.gamma(sp.Rational(n + 1, 2)) / s ** sp.Rational(n + 1, 2)
        tot += v
    return sp.simplify(tot * pref / (2 * sp.pi) ** 4)


SA = {th: sp.factor(gauss_l(outA[th][key])) for th in ('old', 'new')}
rec('A5 old: Schwinger integrand after the loop integral', SA['old'])
rec('A6 new: Schwinger integrand after the loop integral', SA['new'])
rec('A7 old == new after the loop integral', sp.simplify(SA['old'] - SA['new']) == 0)

# ---------------- (B) two-letter operator bubble
outB = {}
for th in ('old', 'new'):
    O, V = operator_O(th, 'Z'), vertex(th, 'Y')
    kinds = {('c', 'As'), ('As', 'c')} if th == 'old' else {('c', 'cb'), ('cb', 'c')}
    res = contract_pairs(th, O, V, 2, kinds, (t1, t2))
    o1, o2 = mom('o1Z'), mom('o2Z')
    qAY = mom('qAY')
    es = {}
    for m in range(4):
        es[o1[m]] = l[m]
        es[o2[m]] = -l[m] - p[m]        # O inserted at momentum p:  o1 + o2 = -p
        es[qAY[m]] = p[m]
    outB[th] = collect(res, es)
rec('B1 two-letter bubble: same external structures', set(outB['old']) == set(outB['new']))
rec('B2 two-letter bubble: integrands identical pointwise', all(sp.simplify(outB['old'][k] - outB['new'][k]) == 0 for k in outB['old']))
rec('B3 two-letter bubble: nonzero', len(outB['old']) > 0)
kB = sorted(outB['old'])[0]
rec('B4 example structure and integrand (old)', (kB, sp.factor(outB['old'][kB])))

# ---------------- (C) ghost self-energy: one gluon line and one ghost line, external c and A^*/cbar
outC = {}
for th in ('old', 'new'):
    V1, V2 = vertex(th, 'X'), vertex(th, 'Y')
    kinds = {('A', 'A'), ('c', 'As'), ('As', 'c')} if th == 'old' else {('A', 'A'), ('c', 'cb'), ('cb', 'c')}
    res = contract_pairs(th, V1, V2, 2, kinds, (t1, t2))
    # keep only: gluon line A_X-A_Y and ghost line c_X -> (As_Y or cb_Y); external c_Y and the A^*/cbar leg of X
    res = [x for x in res if sorted(e[0] for e in x[1]) in (['As', 'c'], ['c', 'cb'])
           and any(e[0] == 'c' and e[3] == 'Yc' for e in x[1])]
    outC[th] = collect(res, {})
# compose old result with j on the external A^*_X leg:  A^*_m(q) -> A^*_m(q) - i q_m cbar(q)
qsX = mom('qsX')
ok_As, ok_cb = True, True
pull = {}
for ext, v in outC['old'].items():
    pull[ext] = pull.get(ext, 0) + v
    asleg = [e for e in ext if e[0] == 'As'][0]
    ext2 = tuple(('cb', e[1], None, e[3]) if e[0] == 'As' else e for e in ext)
    pull[ext2] = sp.expand(pull.get(ext2, 0) - I * qsX[asleg[2]] * v)
newC = outC['new']
keys = set(pull) | set(newC)
rec('C1 ghost self-energy (new) = (former ghost self-energy) o j, all external structures',
    all(sp.simplify(pull.get(k, 0) - newC.get(k, 0)) == 0 for k in keys))
rec('C2 number of external structures (new)', len(newC))
json.dump(RES, open('item3_graphs.json', 'w'), indent=1)
