"""Stage 15: a closed formula for the planar n-loop supercharge Q_n, and its tests.

Q_n acts on n+1 adjacent letters X_0 ... X_n and produces two letters E, E' with 2n derivatives:

   Q_n [X_0(q_0) ... X_n(q_n)] = kappa^n  sum  B_n(X_0..X_n -> E E')  eps(k,k')^n
                                  int_{R_n} d^n alpha d^n beta   with  q_j = alpha_j k + beta_j k'.

  B_n : the chain of antibrackets   (sX_0)_{E U_0} {U_0,V_1} (sX_1)_{V_1 W_1} {W_1,V_2} ... (sX_n)_{V_n E'}
  R_n : pairs (alpha, beta) of points of the n-simplex with
              alpha_0/beta_0 >= alpha_1/beta_1 >= ... >= alpha_n/beta_n ,
        i.e. the 2 x (n+1) matrix (alpha; beta) has non-negative minors; flat measure;
        volume 1/(n! n! (n+1)!).
  kappa = N/(16 pi^2).

For n = 1 this is Theorem 8.1.  For n >= 2 it is a conjecture, tested here against Q^2 = 0.

Parametrisation used for exact integration:  beta = pi_n,  pi_0 = e_0,
pi_j = w_j pi_{j-1} + (1-w_j) e_j,  alpha = sum_j u_j pi_j  with u in the n-simplex;
d alpha d beta = prod_j w_j^(j-1) (1-w_j) dw_j d^n u.
"""
import itertools, math
import sympy as sp
from qops import *


def chain(letters):
    """B_n: dict (E, E') -> coefficient"""
    cur = {}                                   # (E, open letter W) -> coefficient
    for (E, U), a in S[letters[0]].items():
        cur[(E, U)] = cur.get((E, U), 0) + a
    for L in letters[1:]:
        nxt = {}
        for (E, U), a in cur.items():
            for (V, W), b_ in S[L].items():
                if (U, V) in BR:
                    nxt[(E, W)] = nxt.get((E, W), 0) + a * b_ * BR[(U, V)]
        cur = nxt
    return {k: sp.expand(v) for k, v in cur.items() if sp.expand(v) != 0}


_CACHE = {}


def routing(n):
    if n in _CACHE:
        return _CACHE[n]
    u = sp.symbols(f"u0:{n + 1}")
    w = sp.symbols(f"w1:{n + 1}")
    pis = [[sp.Integer(1)] + [sp.Integer(0)] * n]
    for j in range(1, n + 1):
        prev = pis[-1]
        new = [w[j - 1] * prev[i] for i in range(n + 1)]
        new[j] = new[j] + 1 - w[j - 1]
        pis.append(new)
    beta = pis[n]
    alpha = [sp.expand(sum(u[j] * pis[j][i] for j in range(n + 1))) for i in range(n + 1)]
    weight = sp.Mul(*[w[j - 1] ** (j - 1) * (1 - w[j - 1]) for j in range(1, n + 1)])
    _CACHE[n] = (u, w, alpha, [sp.expand(b_) for b_ in beta], weight)
    return _CACHE[n]


def integrate_region(expr, n):
    u, w, _, _, weight = routing(n)
    expr = sp.expand(expr * weight)
    if expr == 0:
        return 0
    P = sp.Poly(expr, *u, *w)
    tot = 0
    for mon, cf in P.terms():
        a, b_ = mon[:n + 1], mon[n + 1:]
        val = sp.Rational(math.prod(math.factorial(x) for x in a), math.factorial(n + sum(a)))
        for x in b_:
            val = val / (x + 1)
        tot += cf * val
    return sp.expand(tot)


def Qn(state, n):
    if n == 0:
        return Q0(state)
    out = {}
    u, w, alpha, beta, _ = routing(n)
    for word, F in state.items():
        for i in range(len(word) - n):
            rules = chain(word[i:i + n + 1])
            if not rules:
                continue
            k, kp = qv(i), qv(i + 1)
            sub = {}
            for j in range(n + 1):
                qa = qv(i + j)
                sub[qa[0]] = alpha[j] * k[0] + beta[j] * kp[0]
                sub[qa[1]] = alpha[j] * k[1] + beta[j] * kp[1]
            for j in range(i + n + 1, len(word)):          # letters to the right move left by n-1
                qa, qb = qv(j), qv(j - n + 1)
                sub[qa[0]], sub[qa[1]] = qb[0], qb[1]
            G = sp.sympify(F).xreplace(sub)
            G = integrate_region(eps(k, kp) ** n * G, n)
            if G == 0:
                continue
            for (E1, E2), cf in rules.items():
                add(out, word[:i] + (E1, E2) + word[i + n + 1:], sign_left(word, i) * cf * G)
    return out


def order(state, m):
    """the order hbar^m of Q^2 applied to the state:  sum_{a+b=m} Q_a Q_b"""
    return comb(*[Qn(Qn(state, b_), a) for a in range(m + 1) for b_ in [m - a]])
