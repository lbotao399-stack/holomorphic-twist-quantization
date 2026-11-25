"""Stage 15, check 5: Q^2 = 0 at order hbar^2 with one derivative determines the first moments
of the two-loop measure, and they are those of the flat measure on R_2.

Q2 [X(q0) Y(q1) Z(q2)] = B_2(XYZ -> E E') eps(k,k')^2 * < F(q_j -> alpha_j k + beta_j k') >,
with an unknown linear functional < >: mass M and first moments a0, a1, b0, b1 of alpha_0, alpha_1,
beta_0, beta_1 (alpha_2 = 1 - alpha_0 - alpha_1 etc.).
"""
import itertools, json, os
from fractions import Fraction as Fr
import sympy as sp
from qops import *
from qn import chain, routing, integrate_region

OUT = os.path.dirname(os.path.abspath(__file__))
M, a0, a1, b0, b1 = syms = sp.symbols("M a0 a1 b0 b1")
A = [a0, a1, M - a0 - a1]
B = [b0, b1, M - b0 - b1]


def Q2m(state):
    out = {}
    for word, F in state.items():
        for i in range(len(word) - 2):
            rules = chain(word[i:i + 3])
            if not rules:
                continue
            k, kp = qv(i), qv(i + 1)
            vs = [v for j in range(3) for v in qv(i + j)]
            sub = {}
            for j in range(i + 3, len(word)):
                qa, qb = qv(j), qv(j - 1)
                sub[qa[0]], sub[qa[1]] = qb[0], qb[1]
            tmp = sp.symbols("t0:6")
            P = sp.Poly(sp.sympify(F).xreplace(dict(zip(vs, tmp))).xreplace(sub), *tmp)
            assert P.total_degree() <= 1
            G = 0
            for mon, cf in P.terms():
                if sum(mon) == 0:
                    G += cf * M
                else:
                    idx = mon.index(1)
                    j, comp = divmod(idx, 2)
                    G += cf * (A[j] * k[comp] + B[j] * kp[comp])
            G = sp.expand(eps(k, kp) ** 2 * G)
            for (E1, E2), cf in rules.items():
                add(out, word[:i] + (E1, E2) + word[i + 3:], sign_left(word, i) * cf * G)
    return out


eqs = []
for n in (2, 3):
    for word in itertools.product(LETTERS, repeat=n):
        st = {word: test_poly(n, 1)}
        tot = comb(Q1(Q1(st)), Q0(Q2m(st)), Q2m(Q0(st)))
        for w, expr in tot.items():
            gens = sorted(expr.free_symbols - set(syms), key=str)
            for cf in sp.Poly(expr, *gens).coeffs():
                eqs.append(sp.expand(cf))
eqs = list({e for e in eqs if e != 0})
sol = sp.solve(eqs, syms, dict=True)
log = {"number of independent-looking equations": len(eqs), "solutions": [{str(k): str(v) for k, v in s.items()} for s in sol]}
u, w, alpha, beta, _ = routing(2)
flat = {"M": integrate_region(sp.Integer(1), 2), "a0": integrate_region(alpha[0], 2), "a1": integrate_region(alpha[1], 2),
        "b0": integrate_region(beta[0], 2), "b1": integrate_region(beta[1], 2)}
log["mass and first moments of the flat measure on R_2"] = {k: str(v) for k, v in flat.items()}
log["the solution is unique and equals the flat measure on R_2"] = (
    len(sol) == 1 and len(sol[0]) == 5 and all(sp.simplify(sol[0][s] - flat[str(s)]) == 0 for s in syms))
for k, v in log.items():
    print(k, ":", v)
json.dump(log, open(os.path.join(OUT, "moments_Q2.json"), "w"), indent=1, default=str)
