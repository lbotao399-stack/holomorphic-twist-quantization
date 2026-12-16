"""Stage 41: Lemma s12a:lem:kernel for an odd gauge-multiplet field (gaugino or ghost).
Two odd fields V, W with antifields Vd, Wd, matter p, pd.  Delta = sum_X (-1)^{|X|+1} d_X d_Xd, with the matter term weighted by
k(V, W) = 3 + 5 V W.  Checked: Delta^2(Vd pd p) = sign * d_V k = sign * 5 W, for |p| = 0, 1; and Delta^2 = 0 for constant k."""
import itertools, json, sys
from fractions import Fraction as Fr
from pathlib import Path
def run(par_p):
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
res = {f'|p| = {pp}': run(pp) for pp in (0, 1)}
print(json.dumps(res, indent=1)); Path(__file__).with_name('bv_kernel_odd.json').write_text(json.dumps(res, indent=1))
sys.exit(1 if any(v is False for r in res.values() for v in r.values()) else 0)
