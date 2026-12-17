#!/usr/bin/env python3
"""Exact finite-dimensional checks of Lemma lem:one-kernel (One Kernel for Bracket and Measure), eq. (eq:one-kernel).

Finite-dimensional BV algebras over Q: gauge-multiplet modes with antifields and matter modes p (and q) with
antifields, Delta = sum_X (-1)^{|X|+1} d_X d_{X^dd} with the matter term weighted by a kernel k depending on the gauge
modes (left derivatives).  Polynomials are dicts {monomial: Fraction}; monomials are tuples of generators in canonical
order with Koszul signs.  Checked exactly, for both matter parities:
  (A) even gauge field V, k(V) = 3 + 5V + 7V^2:
      Delta(pd p) = (-1)^{|pd|} {pd, p}, the derived bracket equals the bracket weighted by k (first line);
      Delta^2(Vd pd p) is proportional to k'(V) with sign (-1)^{|p|+1} (second line);
      constant kernel: product rule with the flat bracket and Delta^2 = 0 on all monomials of degree <= 4.
  (B) odd gauge-multiplet fields V, W (gaugino or ghost), k = 3 + 5VW: Delta^2(Vd pd p) = sign * d_V k.
  (C) cross-species kernel {pd, q} = k(V), |p| = |q|, V even or odd: first line, and second line with sign (-1)^{|p|+1}.
Standard library only.  Exit status 0 when every check holds.
"""
import itertools, json, sys
from fractions import Fraction as Fr


# (A) even gauge field
def run_even(par_p):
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


# (B) odd gauge-multiplet fields
def run_odd(par_p):
    par = {'V': 1, 'Vd': 0, 'W': 1, 'Wd': 0, 'p': par_p, 'pd': (par_p + 1) % 2}
    order = ['V', 'Vd', 'W', 'Wd', 'p', 'pd']
    def canon(g):
        g = list(g); s = 1
        for i in range(len(g)):
            for j in range(len(g) - 1 - i):
                a, b = g[j], g[j + 1]
                if order.index(a) > order.index(b):
                    g[j], g[j + 1] = b, a
                    if par[a] and par[b]: s = -s
        for a, b in zip(g, g[1:]):
            if a == b and par[a]: return 0, None
        return s, tuple(g)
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
        R = {}
        for m, c in P.items(): add(R, m, a * c)
        for m, c in Q.items(): add(R, m, b * c)
        return R
    def dl(P, x):
        R = {}
        for m, c in P.items():
            sign = 1
            for i, y in enumerate(m):
                if y == x:
                    s2, mm = canon(m[:i] + m[i + 1:]); add(R, mm, sign * c * s2)
                    if par[x]: break
                    # even generator: power rule handled by summing over occurrences
                if par[y] and par[x]: sign = -sign
        return R
    def Delta(P, k):
        R = {}
        for f, fd, w in (('V', 'Vd', {(): 1}), ('W', 'Wd', {(): 1}), ('p', 'pd', k)):
            R = lin(R, mul(w, dl(dl(P, fd), f)), 1, (-1) ** (par[f] + 1))
        return R
    k = {(): Fr(3), ('V', 'W'): Fr(5)}
    dVk = {('W',): Fr(5)}
    m = {('Vd', 'pd', 'p') if True else None: 1}
    s, mono = canon(('Vd', 'pd', 'p')); P = {mono: s}
    D2 = Delta(Delta(P, k), k)
    ratio = {mm: str(Fr(D2[mm]) / dVk[mm]) for mm in D2} if set(D2) == set(dVk) else None
    out = {"Delta^2(Vd pd p) proportional to d_V k": ratio is not None and len(set(ratio.values())) == 1,
           "sign": list(set(ratio.values()))[0] if ratio else None}
    ok = True
    gens = order
    for d in range(0, 5):
        for w in itertools.product(gens, repeat=d):
            s, mm = canon(w)
            if s and Delta(Delta({mm: 1}, {(): Fr(3)}), {(): Fr(3)}): ok = False
    out["constant kernel: Delta^2 = 0 on monomials of degree <= 4"] = ok
    return out


# (C) cross-species kernel
def run_cross(pp, pv):
    par = {'V': pv, 'Vd': 1 - pv, 'W': pv, 'Wd': 1 - pv, 'p': pp, 'pd': 1 - pp, 'q': pp, 'qd': 1 - pp}
    order = ['V', 'Vd', 'W', 'Wd', 'p', 'pd', 'q', 'qd']
    def canon(g):
        g = list(g); s = 1
        for i in range(len(g)):
            for j in range(len(g) - 1 - i):
                a, b = g[j], g[j + 1]
                if order.index(a) > order.index(b):
                    g[j], g[j + 1] = b, a
                    if par[a] and par[b]: s = -s
        for a, b in zip(g, g[1:]):
            if a == b and par[a]: return 0, None
        return s, tuple(g)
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
        R = {}
        for m, c in P.items(): add(R, m, a * c)
        for m, c in Q.items(): add(R, m, b * c)
        return R
    def dl(P, x):
        R = {}
        for m, c in P.items():
            sign = 1
            for i, y in enumerate(m):
                if y == x:
                    s2, mm = canon(m[:i] + m[i + 1:]); add(R, mm, sign * c * s2)
                    if par[x]: break
                if par[y] and par[x]: sign = -sign
        return R
    if pv == 0: k = {(): Fr(3), ('V',): Fr(5), ('V', 'V'): Fr(7)}; dk = {(): Fr(5), ('V',): Fr(14)}
    else:       k = {(): Fr(3), ('V', 'W'): Fr(5)};               dk = {('W',): Fr(5)}
    def Delta(P):
        R = {}
        for f, fd in (('V', 'Vd'), ('W', 'Wd')):
            R = lin(R, dl(dl(P, fd), f), 1, (-1) ** (par[f] + 1))
        return lin(R, mul(k, dl(dl(P, 'pd'), 'q')), 1, (-1) ** (par['q'] + 1))
    def br(F, G):          # {F,G} with the kernel {pd, q} = k, {q, pd} by graded antisymmetry
        R = {}
        for f, fd, w in (('V', 'Vd', {(): 1}), ('W', 'Wd', {(): 1})):
            R = lin(R, lin(mul(dr(F, fd), dl(G, f)), mul(dr(F, f), dl(G, fd)), 1, -1))
        R = lin(R, lin(mul(mul(dr(F, 'pd'), dl(G, 'q')), k), mul(mul(dr(F, 'q'), dl(G, 'pd')), k), 1, -1))
        return R
    def dr(P, x):
        R = {}
        for m, c in P.items():
            sign = 1
            for i in range(len(m) - 1, -1, -1):
                y = m[i]
                if y == x:
                    s2, mm = canon(m[:i] + m[i + 1:]); add(R, mm, sign * c * s2)
                    if par[x]: break
                if par[y] and par[x]: sign = -sign
        return R
    s, mono = canon(('pd', 'q')); P = {mono: s}
    one = Delta(P) == {m: (-1) ** par['pd'] * c for m, c in br({('pd',): 1}, {('q',): 1}).items()}
    s, mono = canon(('Vd', 'pd', 'q')); D2 = Delta(Delta({mono: s}))
    ratio = {m: str(Fr(D2[m]) / dk[m]) for m in D2} if set(D2) == set(dk) else None
    return {"Delta(pd q) = (-1)^|pd| {pd,q}": one,
            "Delta^2(Vd pd q) proportional to d_V k": ratio is not None and len(set(ratio.values())) == 1,
            "sign / (-1)^(|p|+1)": (int(Fr(list(set(ratio.values()))[0])) * (-1) ** (pp + 1)) if ratio else None}


if __name__ == '__main__':
    res = {
        'A even gauge field': {f'|p| = {pp}': run_even(pp) for pp in (0, 1)},
        'B odd gauge-multiplet fields': {f'|p| = {pp}': run_odd(pp) for pp in (0, 1)},
        'C cross-species kernel': {f'|p|=|q|={pp}, |V|={pv}': run_cross(pp, pv) for pp in (0, 1) for pv in (0, 1)},
    }
    print(json.dumps(res, indent=1))
    bad = [k for blk in res.values() for r in blk.values() for k, v in r.items() if v is False or v is None]
    # second-line signs: (A), (B) must equal (-1)^{|p|+1}; (C) reports the ratio to (-1)^{|p|+1}, which must be 1
    signs_ok = all(res['A even gauge field'][f'|p| = {pp}']["(2) sign of Delta^2(Vd pd p) / k'(V)"] == str((-1) ** (pp + 1)) for pp in (0, 1))
    signs_ok &= all(res['B odd gauge-multiplet fields'][f'|p| = {pp}']['sign'] == str((-1) ** (pp + 1)) for pp in (0, 1))
    signs_ok &= all(r['sign / (-1)^(|p|+1)'] == 1 for r in res['C cross-species kernel'].values())
    print('all checks hold' if not bad and signs_ok else f'FAILED: {bad}, signs_ok={signs_ok}')
    sys.exit(0 if not bad and signs_ok else 1)
