"""
Definitions (momentum space) for the independent checks; see item1_axioms.py.
Independent check of claim 1 (formulation (A): axioms, H, adjointness, ranks, Lemma 6.5.1, zero modes, real slice,
propagator) and of the matrix part of claim 3 (chain map j, kernel push-forward, compression).

Independence from the authors' code:
  * own Cl(10) realisation (myclifford.py, Pauli tensor products, C solved from C Gamma = Gamma^T C);
  * own slot layout (fields first, antifields second);
  * Q_Psi built as Phi^{-1} Q' Phi from the Chapter-1 table; Q^GF from the Definition;
  * a second, position-space implementation (differential operators on polynomial sections), and adjointness
    tested by exact Gaussian integrals of polynomial x exp(-|x|^2) test sections (integration by parts is
    not assumed);
  * the kernel push-forward (j x j)K and (j x j)P computed directly as j(p) K j(-p)^T, not through j j^dag.
Layout per colour (56): fields  AV 0-3 | AW 4-9 | c 10 | cb 11 | lam 12-27 ;
                       antif.  AsV 28-31 | AsW 32-37 | cs 38 | cbs 39 | lams 40-55 .
Minimal complex (54): drop cb (11) and cbs (39).
"""
import sys, json, random, itertools
import sympy as sp
import myclifford as MC

I = sp.I
p = sp.symbols('p1:5', real=True)
P2 = sum(t * t for t in p)
R, Rs, P16, _ = MC.blocks()          # rho_M : Sigma->Sigma^* (R[M]),  Sigma^*->Sigma (Rs[M]);  (q1,q2)=q1^T P16 q2

SL = {'AV': (0, 4, 0), 'AW': (4, 6, 0), 'c': (10, 1, 1), 'cb': (11, 1, 1), 'lam': (12, 16, 1),
      'AsV': (28, 4, 1), 'AsW': (32, 6, 1), 'cs': (38, 1, 0), 'cbs': (39, 1, 0), 'lams': (40, 16, 0)}
N56 = 56
FIELD_SLOTS = ['AV', 'AW', 'c', 'cb', 'lam']


def r(n):
    s = SL[n]
    return list(range(s[0], s[0] + s[1]))


def par_vec():
    v = [0] * N56
    for n, (a, d, pa) in SL.items():
        for i in range(a, a + d):
            v[i] = pa
    return v


PAR = par_vec()
Pi = sp.diag(*[(-1) ** t for t in PAR])


def rho_p(q, star=False):
    M = sp.zeros(16, 16)
    for m in range(4):
        M += q[m] * (Rs[m] if star else R[m])
    return M


def Omega():
    """<u e^{ipx}, w e^{-ipx}> = u^T Om w.  Even members A, c^*, cbar^*, lambda^*."""
    O = sp.zeros(N56, N56)
    for a, b in [('AV', 'AsV'), ('AW', 'AsW')]:
        for k, l in zip(r(a), r(b)):
            O[k, l] = 1
            O[l, k] = -1
    for ev, od in [('cs', 'c'), ('cbs', 'cb')]:
        k, l = r(ev)[0], r(od)[0]
        O[k, l] = 1
        O[l, k] = -1
    # <lambda^* e0, lambda e1> = (e1, e0)_{Sigma x Sigma^*} = e1^T P16 e0
    for ia, a in enumerate(r('lam')):
        for ib, b in enumerate(r('lams')):
            if P16[ia, ib] != 0:
                O[b, a] = P16[ia, ib]
                O[a, b] = -P16[ia, ib]
    return O


OM = Omega()


def Qmin_on56(q):
    """Q of Proposition c1-Q (Chapter 1 table), placed in the 56 layout (zero on cb, cbs)."""
    q2 = sum(t * t for t in q)
    Q = sp.zeros(N56, N56)
    c0 = r('c')[0]
    for m, k in enumerate(r('AV')):
        Q[k, c0] = -I * q[m]                                    # c -> -dc
    for m, k in enumerate(r('AsV')):
        for n, l in enumerate(r('AV')):
            Q[k, l] = -sp.Rational(1, 2) * ((q2 if m == n else 0) - q[m] * q[n])   # A_V -> -1/2 d^*d A
    for k, l in zip(r('AsW'), r('AW')):
        Q[k, l] = -sp.Rational(1, 2) * q2
    cs0 = r('cs')[0]
    for m, l in enumerate(r('AsV')):
        Q[cs0, l] = -I * q[m]                                   # A^* -> d^*(A^*|_V)
    rp = rho_p(q)
    for a, k in enumerate(r('lams')):
        for b, l in enumerate(r('lam')):
            Q[k, l] = I * rp[a, b]                              # lambda -> dslash lambda
    return Q


def Qprime(q, alpha=-sp.Rational(1, 2)):
    Q = Qmin_on56(q)
    Q[r('cb')[0], r('cbs')[0]] = alpha                          # cbar^* -> alpha cbar^* (slot cbar)
    return Q


def Nmap(q, a1=-1, a2=1):
    """Phi = 1 + N : cbar -> a1 d cbar (slot A^*|_V), A|_V -> a2 d^*A|_V (slot cbar^*)."""
    N = sp.zeros(N56, N56)
    for m, k in enumerate(r('AsV')):
        N[k, r('cb')[0]] = a1 * I * q[m]
    for m, l in enumerate(r('AV')):
        N[r('cbs')[0], l] = a2 * (-I * q[m])
    return N


def QPsi(q, alpha=-sp.Rational(1, 2)):
    N = Nmap(q)
    return ((sp.eye(N56) - N) * Qprime(q, alpha) * (sp.eye(N56) + N)).applyfunc(sp.expand)


def QGF(q):
    G = sp.zeros(N56, N56)
    for a, b in [('AV', 'AsV'), ('AW', 'AsW')]:
        for k, l in zip(r(a), r(b)):
            G[k, l] = -2
    rps = rho_p(q, star=True)
    for a, k in enumerate(r('lam')):
        for b, l in enumerate(r('lams')):
            G[k, l] = -I * rps[a, b]                            # lambda^* -> -dslash lambda^*
    G[r('c')[0], r('cbs')[0]] = 1                               # cbar^* -> cbar^* (slot c)
    G[r('cb')[0], r('cs')[0]] = -1                              # c^* -> -c^* (slot cbar)
    return G


def neg(q):
    return tuple(-t for t in q)


def zero(M):
    return all(sp.expand(x) == 0 for x in M)


