"""Stage 41: Lemma s12a:lem:kernel with a cross-species matter kernel {p^dd, q} = k(V) (|p| = |q|), V even or odd.
Delta = sum_X (-1)^{|X|+1} d_X d_Xd + (-1)^{|q|+1} k d_q d_pd.  Checked: Delta(pd q) = (-1)^{|pd|} {pd, q} = (-1)^{|pd|} k and
Delta^2(Vd pd q) = (-1)^{|p|+1} d_V k (left derivative), for |p| = 0, 1 and |V| = 0, 1."""
import itertools, json, sys
from fractions import Fraction as Fr
from pathlib import Path
def run(pp, pv):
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
res = {f'|p|=|q|={pp}, |V|={pv}': run(pp, pv) for pp in (0, 1) for pv in (0, 1)}
print(json.dumps(res, indent=1)); Path(__file__).with_name('bv_kernel_cross.json').write_text(json.dumps(res, indent=1))
sys.exit(1 if any(v is False or v == -1 for r in res.values() for v in r.values()) else 0)
