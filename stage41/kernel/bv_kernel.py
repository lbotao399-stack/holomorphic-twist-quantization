"""Stage 41, Paper I Lemma s12a:lem:kernel: one kernel for the BV Laplacian and the bracket.

Finite-dimensional model of Axiom ax:bracket: one gauge mode V (even) with antifield Vd (odd), one matter mode p of
parity |p| with antifield pd of parity |p|+1.  The Laplacian is
    Delta = (-1)^{|V|+1} d_V d_Vd + (-1)^{|p|+1} k(V) d_p d_pd        (left derivatives),
with a matter kernel k(V) = k0 + k1 V + k2 V^2.  Checked, exactly:
  (1) the derived bracket of Delta on the pair: Delta(pd p) = (-1)^{|pd|} {pd, p}_Delta = (-1)^{|pd|} * (+-) k(V);
  (2) Delta^2 (Vd pd p) = (sign) * k'(V)            -> Delta^2 = 0 iff k is V-independent;
  (3) for k1 = k2 = 0 the product rule holds with the flat bracket of eq:bracket and Delta^2 = 0 on all monomials of
      degree <= 4.
Polynomials are dicts {monomial: coefficient}; a monomial is a tuple of generator names in canonical order.
"""
import itertools, json, sys
from fractions import Fraction as Fr
from pathlib import Path

def run(par_p):
    par = {'V': 0, 'Vd': 1, 'p': par_p, 'pd': (par_p + 1) % 2}
    order = ['V', 'Vd', 'p', 'pd']

    def canon(gens):
        """sort a word of generators; return (sign, monomial) or (0, None) if an odd generator repeats"""
        g = list(gens); sign = 1
        for i in range(len(g)):                      # bubble sort with Koszul signs
            for j in range(len(g) - 1 - i):
                a, b = g[j], g[j + 1]
                if order.index(a) > order.index(b):
                    g[j], g[j + 1] = b, a
                    if par[a] and par[b]: sign = -sign
        for a, b in zip(g, g[1:]):
            if a == b and par[a]: return 0, None
        return sign, tuple(g)

    def add(P, m, c):
        if c: P[m] = P.get(m, 0) + c
        if m in P and P[m] == 0: del P[m]

    def mul(P, Q):
        R = {}
        for (m1, c1), (m2, c2) in itertools.product(P.items(), Q.items()):
            s, m = canon(m1 + m2)
            if s: add(R, m, s * c1 * c2)
        return R

    def lin(P, Q, a=1, b=1):
        R = dict()
        for m, c in P.items(): add(R, m, a * c)
        for m, c in Q.items(): add(R, m, b * c)
        return R

    def dl(P, x):
        """left derivative d/dx"""
        R = {}
        for m, c in P.items():
            sign = 1
            for i, y in enumerate(m):
                if y == x:
                    s2, mm = canon(m[:i] + m[i + 1:])
                    add(R, mm if mm is not None else (), sign * c * (s2 if s2 else 0))
                    if par[x]: break                 # odd generator appears once
                if par[y]: sign = -sign if par[x] else sign
        return R

    def dr(P, x):
        """right derivative d/dx (from the right)"""
        R = {}
        for m, c in P.items():
            sign = 1
            for i in range(len(m) - 1, -1, -1):
                y = m[i]
                if y == x:
                    s2, mm = canon(m[:i] + m[i + 1:])
                    add(R, mm if mm is not None else (), sign * c * (s2 if s2 else 0))
                    if par[x]: break
                if par[y]: sign = -sign if par[x] else sign
        return R

    def parity(P):
        ps = {sum(par[g] for g in m) % 2 for m in P}
        assert len(ps) <= 1, 'inhomogeneous'
        return ps.pop() if ps else 0

    k = {(): Fr(3), ('V',): Fr(5), ('V', 'V'): Fr(7)}          # k(V) = 3 + 5V + 7V^2
    kp = {(): Fr(5), ('V',): Fr(14)}                           # k'(V)

    def Delta(P, kern):
        a = dl(dl(P, 'Vd'), 'V')
        b = mul(kern, dl(dl(P, 'pd'), 'p'))
        return lin(a, b, (-1) ** (par['V'] + 1), (-1) ** (par['p'] + 1))

    def bracket_flat(F, G, kern):
        """{F,G} of eq:bracket with the matter pairing weighted by kern"""
        R = {}
        for f, fd, w in (('V', 'Vd', {(): 1}), ('p', 'pd', kern)):
            t1 = mul(mul(dr(F, fd), dl(G, f)), w)
            t2 = mul(mul(dr(F, f), dl(G, fd)), w)
            R = lin(R, lin(t1, t2, 1, -1))
        return R

    def derived(F, G, kern):
        sF = (-1) ** parity(F)
        R = lin(Delta(mul(F, G), kern), mul(Delta(F, kern), G), 1, -1)
        R = lin(R, mul(F, Delta(G, kern)), 1, -sF)
        return {m: sF * c for m, c in R.items()}

    out = {}
    pd, p, Vd = {('pd',): 1}, {('p',): 1}, {('Vd',): 1}
    sgn_pd = (-1) ** par['pd']
    out['(1) Delta(pd p) = (-1)^|pd| {pd,p}_Delta'] = Delta(mul(pd, p), k) == {m: sgn_pd * c for m, c in derived(pd, p, k).items()}
    out['(1) {pd,p}_Delta = {pd,p} weighted by k'] = derived(pd, p, k) == bracket_flat(pd, p, k)
    D2 = Delta(Delta(mul(Vd, mul(pd, p)), k), k)
    ratio = None
    if D2:
        ratio = {m: str(Fr(D2[m]) / kp[m]) for m in D2}
    out['(2) Delta^2(Vd pd p) proportional to k\'(V)'] = set(D2) == set(kp) and len(set(ratio.values())) == 1
    out['(2) sign of Delta^2(Vd pd p) / k\'(V)'] = list(set(ratio.values()))[0] if ratio else None
    k0 = {(): Fr(3)}
    gens = ['V', 'Vd', 'p', 'pd']
    ok_rule, ok_sq = True, True
    monos = set()
    for d in range(0, 5):
        for w in itertools.product(gens, repeat=d):
            s, m = canon(w)
            if s: monos.add(m)
    monos = sorted(monos)
    for m in monos:
        P = {m: 1}
        if Delta(Delta(P, k0), k0): ok_sq = False
    for m1 in monos:
        for m2 in monos:
            if len(m1) + len(m2) > 4: continue
            F, G = {m1: 1}, {m2: 1}
            if derived(F, G, k0) != bracket_flat(F, G, k0): ok_rule = False
    out['(3) constant kernel: product rule with the flat bracket (degree <= 4)'] = ok_rule
    out['(3) constant kernel: Delta^2 = 0 (degree <= 4)'] = ok_sq
    D2const = Delta(Delta(mul(Vd, mul(pd, p)), k0), k0)
    out['(3) constant kernel: Delta^2(Vd pd p) = 0'] = D2const == {}
    return out

res = {f'|p| = {pp}': run(pp) for pp in (0, 1)}
print(json.dumps(res, indent=1))
Path(__file__).with_name('bv_kernel.json').write_text(json.dumps(res, indent=1))
bad = [k for r in res.values() for k, v in r.items() if v is False]
sys.exit(1 if bad else 0)
