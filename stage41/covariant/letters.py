"""Stage 41, Paper I Lemma fan:letters (1), (4): s_0 closes on polarized covariant letters.

Adjoint letters (graded commutators) and matter letters (left multiplication). Free graded associative algebra over Q[i g] with matrix-valued jets along one polarization x (D := x.nabla_+):
  V_j = (x.d_+)^j (x.V_+)   even        c_j  = (x.d_+)^j c        odd
  L_j = (x.d_+)^j (x.lbar)  odd         Y_j  = (x.d_+)^j Y        parity py (adjoint-valued letter)
Matrices: rho(t_A) a^A is written as the matrix a; the adjoint action is the graded commutator.
  D F = dF - i g [V_0, F]                        (d: the jet shift X_j -> X_{j+1}, an even derivation)
  s_0 V = -(D c) - 2 L_0,  s_0 c = -i g c c,  s_0 L = -i g [c, L]_+,  s_0 Y = -i g [c, Y]_grad
Checked exactly for k <= 6, py in {0, 1}:
  (0) s_0^2 = 0 on V_j, c_j, L_j, Y_j  (j <= 3);
  (1) s_0 D^k Y = -i g [c, D^k Y] + 2 i g sum_{a<k} binom(k, a+1) [D^a L, D^{k-1-a} Y]   (graded commutators);
  (4) D^k c + 2 D^{k-1} L lies in the two-sided ideal of {V_j, (s_0 V)_j}, i.e. vanishes at V_j = 0, (s_0V)_j = 0.
"""
import json, sys
from fractions import Fraction as Fr
from math import comb
from pathlib import Path

G = 'g'                                   # coefficients: dict {(power of (i g)): Fraction}
def cadd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + v
        if r[k] == 0: del r[k]
    return r
def cmul(a, b):
    r = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            r[k1 + k2] = r.get(k1 + k2, 0) + v1 * v2
    return {k: v for k, v in r.items() if v}
def cnum(x, ig=0): return {ig: Fr(x)} if x else {}

def run(py, matter=False):
    PAR = {'V': 0, 'c': 1, 'L': 1, 'Y': py, 'W': 1}     # W_j stands for (s_0 V)_j in check (4)
    def par_word(w): return sum(PAR[x[0]] for x in w) % 2
    def add(P, w, c):
        if not c: return
        P[w] = cadd(P.get(w, {}), c)
        if not P[w]: del P[w]
    def lin(*terms):
        R = {}
        for s, P in terms:
            for w, c in P.items(): add(R, w, cmul(s, c))
        return R
    def mul(P, Q):
        R = {}
        for w1, c1 in P.items():
            for w2, c2 in Q.items(): add(R, w1 + w2, cmul(c1, c2))
        return R
    def gen(n, j): return {((n, j),): cnum(1)}
    one, ig, m1 = cnum(1), cnum(1, 1), cnum(-1)
    def parity(P):
        ps = {par_word(w) for w in P}
        assert len(ps) <= 1
        return ps.pop() if ps else 0
    def comm(A, B):                      # graded commutator
        s = -1 if (parity(A) and parity(B)) else 1
        return lin((one, mul(A, B)), (cnum(-s), mul(B, A)))
    def derivation(P, on_gen, odd):
        R = {}
        for w, c in P.items():
            sign = 1
            for i, x in enumerate(w):
                img = on_gen(x)
                if img:
                    left = {w[:i]: cnum(sign)}; right = {w[i + 1:]: one}
                    R = lin((one, R), (c, mul(mul(left, img), right)))
                if odd and PAR[x[0]]: sign = -sign
        return R
    d = lambda P: derivation(P, lambda x: gen(x[0], x[1] + 1), False)
    V0 = gen('V', 0)
    def D(P): return lin((one, d(P)), (cmul(m1, ig), comm(V0, P)))
    def Dm(P): return lin((one, d(P)), (cmul(m1, ig), mul(V0, P)))
    def Dn(P, n, f=None):
        f = f or D
        for _ in range(n): P = f(P)
        return P
    act = (lambda A, B: mul(A, B)) if matter else comm
    DY = Dm if matter else D
    c0, L0, Y0 = gen('c', 0), gen('L', 0), gen('Y', 0)
    sV = lin((m1, D(c0)), (cnum(-2), L0))                # s_0 V = -D c - 2 L
    base = {'V': sV, 'c': cmul(m1, ig) and lin((cmul(m1, ig), mul(c0, c0))),
            'L': lin((cmul(m1, ig), comm(c0, L0))), 'Y': lin((cmul(m1, ig), act(c0, Y0)))}
    def dn(P, n):
        for _ in range(n): P = d(P)
        return P
    def s0_gen(x):
        name, j = x
        if name == 'W': return {}
        return dn(base[name], j)                          # s_0 commutes with the jet shift
    s0 = lambda P: derivation(P, s0_gen, True)
    out = {}
    ok0 = all(s0(s0(gen(n, j))) == {} for n in ('V', 'c', 'L', 'Y') for j in range(4))
    out['(0) s_0^2 = 0 on generators, j <= 3'] = ok0
    for k in range(0, 7):
        lhs = s0(Dn(Y0, k, DY))
        rhs = lin((cmul(m1, ig), act(c0, Dn(Y0, k, DY))))
        for a in range(k):
            rhs = lin((one, rhs), (cmul(cnum(2 * comb(k, a + 1)), ig), act(Dn(L0, a), Dn(Y0, k - 1 - a, DY))))
        out[f'(1) k = {k}'] = (lin((one, lhs), (m1, rhs)) == {})
    for k in range(1, 7):
        X = lin((one, Dn(c0, k)), (cnum(2), Dn(L0, k - 1)))
        # substitute: express D c via (s_0 V): D c = -2 L - W, W_j := (s_0 V)_j  (an independent odd generator)
        def subst(P):
            R = {}
            for w, c in P.items():
                term = {(): c}
                for x in w:
                    if x[0] == 'c' and x[1] >= 1:
                        # c_j = d^{j-1}(D c + i g [V0, c]) ; D c = -2 L_0 - W_0
                        img = dn(lin((cnum(-2), L0), (m1, gen('W', 0)), (ig, comm(V0, c0))), x[1] - 1)
                        img = subst(img)
                    else:
                        img = {(x,): one}
                    term = mul(term, img)
                R = lin((one, R), (one, term))
            return R
        Xs = subst(X)
        ideal_free = {w: c for w, c in Xs.items() if not any(x[0] in ('V', 'W') for x in w)}
        out[f'(4) k = {k}: D^k c + 2 D^(k-1) L in ideal(V_j, (s_0V)_j)'] = (ideal_free == {})
    return out

res = {f'|Y| = {py}, {"matter" if m else "adjoint"}': run(py, m) for py in (0, 1) for m in (False, True)}
print(json.dumps(res, indent=1))
Path(__file__).with_name('letters.json').write_text(json.dumps(res, indent=1))
sys.exit(1 if any(v is False for r in res.values() for v in r.values()) else 0)
