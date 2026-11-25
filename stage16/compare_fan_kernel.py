"""Stage 16: the fan kernel of Li-Liu-Chang, "Holomorphic Feynman diagrams in four dimensions and the quantum BPS
ring" (arXiv:2611.24160; repository lbotao399-stack/All-loop-holomorphic-kernels, main.tex, Theorem b-00088 and
Theorem thm-sum-all-kernels (i)), against the flat measure on R_n of this stage.

Their kernel: current-division coordinates r_1..r_{2n} on (0,1)^{2n-2} x {r_{2n-1}, r_{2n} > 0, r_{2n-1} + r_{2n} < 1},
density  w(r) = prod_{j=1}^{n-1} r_{2j-1}^{n-j} r_{2j} (1-r_{2j})^{j-1} * r_{2n}^{n-1},
output points x_1(r,z) = sum_i alpha_i(r) z_i,  x_{n+1}(r,z) = sum_i beta_i(r) z_i   (their eq-sum-N4-points).
Ours: the flat measure d^n alpha d^n beta on R_n = {(alpha, beta) in simplex^2 : alpha_0/beta_0 >= ... >= alpha_n/beta_n},
their vertex i  <->  our vertex v_{i-1}.

Checks (exact rational arithmetic):
 (1) at random points r: alpha, beta lie in the simplex and satisfy the chain of inequalities of R_n;
 (2) at random points r: |det d(alpha_1..alpha_n, beta_1..beta_n)/dr| = w(r)   (so w(r) d^{2n}r = d^n alpha d^n beta);
 (3) total mass  int w = 1/((n!)^3 (n+1)) = vol R_n;
 (4) all moments  int w alpha^a beta^b  equal the moments of the flat measure on R_n computed with the
     independent parametrisation of stage15/qn.py, up to a total degree D.
"""
import sys, os, json, math, random, itertools, time
from fractions import Fraction as Fr
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage15"))
from qn import routing
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def theirs(n):
    r = sp.symbols(f"r1:{2 * n + 1}")
    R = lambda k: r[k - 1]
    prod = lambda it: sp.Mul(*list(it))
    alpha = [sp.Integer(0)] * (n + 1)          # alpha[i-1] = coefficient of z_i in x_1
    beta = [sp.Integer(0)] * (n + 1)
    for j in range(1, n + 1):
        pre = (1 - R(2 * j - 1)) * prod(R(2 * k - 1) for k in range(1, j))
        alpha[0] += pre * prod(1 - R(2 * k) for k in range(1, j))
        for i in range(2, j + 1):
            alpha[i - 1] += pre * R(2 * i - 2) * prod(1 - R(2 * k) for k in range(i, j))
    alpha[n] += prod(R(2 * k - 1) for k in range(1, n + 1))
    beta[0] += R(2 * n) * prod(1 - R(2 * k) for k in range(1, n))
    for i in range(2, n + 1):
        beta[i - 1] += R(2 * n) * R(2 * i - 2) * prod(1 - R(2 * k) for k in range(i, n))
    beta[n] += 1 - R(2 * n)
    w = prod(R(2 * j - 1) ** (n - j) * R(2 * j) * (1 - R(2 * j)) ** (j - 1) for j in range(1, n)) * R(2 * n) ** (n - 1)
    return r, [sp.expand(a) for a in alpha], [sp.expand(b) for b in beta], sp.expand(w)


def integrate_theirs(expr, r, n):
    """int over (0,1)^{2n-2} x simplex(r_{2n-1}, r_{2n}) of a polynomial"""
    P = sp.Poly(sp.expand(expr), *r)
    tot = Fr(0)
    for mon, cf in P.terms():
        v = Fr(1)
        for k in range(2 * n - 2):
            v /= mon[k] + 1
        a, b = mon[2 * n - 2], mon[2 * n - 1]
        v *= Fr(math.factorial(a) * math.factorial(b), math.factorial(a + b + 2))
        tot += Fr(int(sp.numer(cf)), int(sp.denom(cf))) * v
    return tot


def integrate_ours(expr, n):
    u, w_, al, be, weight = routing(n)
    P = sp.Poly(sp.expand(expr * weight), *u, *w_)
    tot = Fr(0)
    for mon, cf in P.terms():
        a, b = mon[:n + 1], mon[n + 1:]
        v = Fr(math.prod(math.factorial(x) for x in a), math.factorial(n + sum(a)))
        for x in b:
            v /= x + 1
        tot += Fr(int(sp.numer(cf)), int(sp.denom(cf))) * v
    return tot


def random_point(n, rng):
    pt = [Fr(rng.randint(1, 97), 98) for _ in range(2 * n - 2)]
    while True:
        a, b = Fr(rng.randint(1, 97), 98), Fr(rng.randint(1, 97), 98)
        if a + b < 1:
            return pt + [a, b]


if __name__ == "__main__":
    rng = random.Random(7)
    log, t0 = {}, time.time()
    DEG = {1: 6, 2: 4, 3: 3, 4: 2, 5: 2}
    for n in range(1, 6):
        r, al, be, w = theirs(n)
        ok1 = ok2 = True
        J = sp.Matrix([[sp.diff(f, x) for x in r] for f in al[1:] + be[1:]])
        for _ in range(6):
            pt = random_point(n, rng)
            sub = dict(zip(r, [sp.Rational(p.numerator, p.denominator) for p in pt]))
            A = [al_.subs(sub) for al_ in al]
            B = [be_.subs(sub) for be_ in be]
            ok1 &= sum(A) == 1 and sum(B) == 1 and all(x >= 0 for x in A + B) and \
                   all(A[j - 1] * B[j] - A[j] * B[j - 1] >= 0 for j in range(1, n + 1))
            ok2 &= abs(J.subs(sub).det()) == w.subs(sub)
        mass = integrate_theirs(w, r, n)
        ok3 = mass == Fr(1, math.factorial(n) ** 3 * (n + 1))
        u, w_, al_o, be_o, _ = routing(n)
        ok4, cnt = True, 0
        for deg in range(1, DEG[n] + 1):
            for mon in itertools.combinations_with_replacement(range(2 * n + 2), deg):
                f_t = sp.Mul(*[(al + be)[k] for k in mon])
                f_o = sp.Mul(*[(al_o + be_o)[k] for k in mon])
                ok4 &= integrate_theirs(w * f_t, r, n) == integrate_ours(f_o, n)
                cnt += 1
        log[f"n = {n}"] = {"(1) points lie in R_n (6 random points)": bool(ok1),
                           "(2) |Jacobian| = their density (6 random points)": bool(ok2),
                           "(3) total mass = 1/((n!)^3 (n+1))": bool(ok3), "total mass": str(mass),
                           f"(4) all moments up to degree {DEG[n]} equal those of the flat measure on R_n": bool(ok4),
                           "number of moments compared": cnt}
        print(f"n = {n}:", log[f"n = {n}"], f"[{time.time() - t0:.0f}s]", flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "compare_fan_kernel.json"), "w"), indent=1)
