"""
Position-space version of claim 1: Q_Psi = Phi^{-1} Q' Phi and Q^GF as explicit differential operators on
sections (polynomial, and polynomial x exp(-|x|^2)), with
  (a) Q^2 = 0, (Q^GF)^2 = 0, Q Q^GF + Q^GF Q = -d^2 on every component of every slot (random polynomial sections);
  (b) adjointness of Q and Q^GF from exact Gaussian integrals (no integration by parts assumed);
  (c) 1/2 <A, Q A> = -1/4 int ((dA,dA) + (d^*A|_V)^2) on Gaussian test sections;
  (d) the Lagrangian Im Q^GF (field slots) is isotropic for <,>.
Own Cl(10) realisation (myclifford.py).
"""
import random, json, itertools
import sympy as sp
import myclifford as MC

X = sp.symbols('x1:5', real=True)
R, Rs, P16, _ = MC.blocks()
half = sp.Rational(1, 2)
SLOTS = {  # name: (dim, parity)
    'AV': (4, 0), 'AW': (6, 0), 'c': (1, 1), 'cb': (1, 1), 'lam': (16, 1),
    'AsV': (4, 1), 'AsW': (6, 1), 'cs': (1, 0), 'cbs': (1, 0), 'lams': (16, 0)}
NAMES = list(SLOTS)
GAUSS = False      # when True, every function f stands for f * exp(-|x|^2): derivatives act as D_m f = f_m - 2 x_m f


def D(f, m):
    f = sp.expand(f)
    return sp.expand(sp.diff(f, X[m]) - (2 * X[m] * f if GAUSS else 0))


def zero_sec():
    return {n: [sp.Integer(0)] * SLOTS[n][0] for n in NAMES}


def add(a, b, s=1):
    return {n: [sp.expand(x + s * y) for x, y in zip(a[n], b[n])] for n in NAMES}


def grad(f):
    return [D(f, m) for m in range(4)]


def dstar(w):
    return -sum(D(w[m], m) for m in range(4))


def dstard_1form(w):
    # (d^*dA)_m = -sum_n d_n (d_n A_m - d_m A_n)
    return [sp.expand(-sum(D(D(w[m], n) - D(w[n], m), n) for n in range(4))) for m in range(4)]


def lap(f):
    return sp.expand(-sum(D(D(f, m), m) for m in range(4)))      # positive Laplacian d^*d on functions


def dslash(lam):          # Sigma -> Sigma^*
    out = [sp.Integer(0)] * 16
    for m in range(4):
        dl = [D(x, m) for x in lam]
        for a in range(16):
            out[a] += sum(R[m][a, b] * dl[b] for b in range(16) if R[m][a, b] != 0)
    return [sp.expand(x) for x in out]


def dslash_star(lams):    # Sigma^* -> Sigma
    out = [sp.Integer(0)] * 16
    for m in range(4):
        dl = [D(x, m) for x in lams]
        for a in range(16):
            out[a] += sum(Rs[m][a, b] * dl[b] for b in range(16) if Rs[m][a, b] != 0)
    return [sp.expand(x) for x in out]


def Qprime(e, alpha=-half):
    o = zero_sec()
    o['AV'] = [-x for x in grad(e['c'][0])]                                       # c -> -dc
    o['AsV'] = [-half * x for x in dstard_1form(e['AV'])]                         # A_V -> -1/2 d^*d A
    o['AsW'] = [-half * lap(x) for x in e['AW']]                                  # A_W -> -1/2 d^*d A
    o['cs'] = [dstar(e['AsV'])]                                                   # A^* -> d^* A^*|_V
    o['lams'] = dslash(e['lam'])                                                  # lambda -> dslash lambda
    o['cb'] = [alpha * e['cbs'][0]]                                               # cbar^* -> alpha cbar^*
    return {n: [sp.expand(x) for x in o[n]] for n in NAMES}


def Nmap(e):
    o = zero_sec()
    o['AsV'] = [-x for x in grad(e['cb'][0])]                                     # cbar -> -d cbar
    o['cbs'] = [dstar(e['AV'])]                                                   # A_V -> d^*A_V
    return o


def Phi(e):
    return add(e, Nmap(e))


def Phiinv(e):
    return add(e, Nmap(e), -1)


def Q(e):
    return Phiinv(Qprime(Phi(e)))


def QGF(e):
    o = zero_sec()
    o['AV'] = [-2 * x for x in e['AsV']]
    o['AW'] = [-2 * x for x in e['AsW']]
    o['lam'] = [-x for x in dslash_star(e['lams'])]
    o['c'] = [e['cbs'][0]]
    o['cb'] = [-e['cs'][0]]
    return o


def rpoly(deg=3, k=3):
    mons = [m for m in itertools.product(range(deg + 1), repeat=4) if sum(m) <= deg]
    return sp.expand(sum(random.randint(-k, k) * sp.Mul(*[X[i] ** m[i] for i in range(4)]) for m in random.sample(mons, 6)))


def rsec(slots=None, deg=3):
    e = zero_sec()
    for n in (slots or NAMES):
        e[n] = [rpoly(deg) for _ in range(SLOTS[n][0])]
    return e


def is_zero_sec(e):
    return all(sp.expand(x) == 0 for n in NAMES for x in e[n])


RES = {}


def rec(k, v):
    RES[k] = v
    print(k, ':', v, flush=True)


random.seed(5)
# (a) polynomial sections
ok_Q2 = ok_G2 = ok_H = True
for trial in range(3):
    e = rsec(deg=4)
    ok_Q2 &= is_zero_sec(Q(Q(e)))
    ok_G2 &= is_zero_sec(QGF(QGF(e)))
    H = add(Q(QGF(e)), QGF(Q(e)))
    ok_H &= all(sp.expand(H[n][i] - lap(e[n][i])) == 0 for n in NAMES for i in range(SLOTS[n][0]))
rec('P1 position space: Q^2 = 0 on random polynomial sections', ok_Q2)
rec('P2 position space: (QGF)^2 = 0', ok_G2)
rec('P3 position space: Q QGF + QGF Q = -d^2 on every component of every slot', ok_H)

# (b) adjointness by exact Gaussian integrals
GAUSS = True


def gint(poly):
    """int_{R^4} poly(x) exp(-2|x|^2) d^4x, exact."""
    poly = sp.Poly(sp.expand(poly), *X)
    tot = 0
    for mon, cf in poly.terms():
        v = cf
        for n in mon:
            if n % 2:
                v = 0
                break
            v *= sp.gamma(sp.Rational(n + 1, 2)) / 2 ** sp.Rational(n + 1, 2)
        tot += v
    return sp.nsimplify(sp.simplify(tot))


def pairing(e0, e1):
    """<e0,e1> = int e0^T Omega e1 (fibre pairing of Definition c1-pairing), sections = poly x Gaussian."""
    s = 0
    for a, b in [('AV', 'AsV'), ('AW', 'AsW'), ('cs', 'c'), ('cbs', 'cb')]:
        s += sum(x * y for x, y in zip(e0[a], e1[b])) - sum(x * y for x, y in zip(e0[b], e1[a]))
    # <lambda^* e0, lambda e1> = (e1, e0) = e1^T P16 e0
    for ia in range(16):
        for ib in range(16):
            if P16[ia, ib] != 0:
                s += P16[ia, ib] * (e1['lam'][ia] * e0['lams'][ib] - e0['lam'][ia] * e1['lams'][ib])
    return gint(s)


def single(n, deg=2):
    return rsec([n], deg)


badQ, badG = [], []
for n0 in NAMES:
    for n1 in NAMES:
        e0, e1 = single(n0), single(n1)
        s0 = SLOTS[n0][1]
        a = pairing(Q(e0), e1) + (-1) ** s0 * pairing(e0, Q(e1))
        b = pairing(QGF(e0), e1) - (-1) ** s0 * pairing(e0, QGF(e1))
        if sp.simplify(a) != 0:
            badQ.append((n0, n1, a))
        if sp.simplify(b) != 0:
            badG.append((n0, n1, b))
rec('P4 Gaussian integrals: <Qe0,e1> + (-1)^|e0| <e0,Qe1> = 0 on all 100 slot pairs (failures)', badQ)
rec('P5 Gaussian integrals: <QGF e0,e1> - (-1)^|e0| <e0,QGF e1> = 0 on all 100 slot pairs (failures)', badG)
# negative control: QGF with the adjointness of Q
negG = 0
for n0 in NAMES:
    for n1 in NAMES:
        e0, e1 = single(n0), single(n1)
        b = pairing(QGF(e0), e1) + (-1) ** SLOTS[n0][1] * pairing(e0, QGF(e1))
        if sp.simplify(b) != 0:
            negG += 1
rec('P5neg number of slot pairs where QGF fails the adjointness of Q (must be > 0)', negG)
# (c) free action of A
e = rsec(['AV', 'AW'], 2)
lhs = half * pairing(e, Q(e))
AV, AW = e['AV'], e['AW']
dAdA = sum((D(AV[n], m) - D(AV[m], n)) ** 2 for m in range(4) for n in range(m + 1, 4)) + sum(D(AW[I], m) ** 2 for m in range(4) for I in range(6))
rhs = -sp.Rational(1, 4) * gint(dAdA + dstar(AV) ** 2)
rec('P6 1/2 <A,QA> = -1/4 int ((dA,dA) + (d^*A|_V)^2)', sp.simplify(lhs - rhs) == 0)
rhs_old = -sp.Rational(1, 4) * gint(dAdA)
rec('P6neg it differs from the former -1/4 int (dA,dA) (Feynman term present)', sp.simplify(lhs - rhs_old) != 0)
# (d) Lagrangian isotropic
iso = True
for n0 in ['AV', 'AW', 'c', 'cb', 'lam']:
    for n1 in ['AV', 'AW', 'c', 'cb', 'lam']:
        if pairing(QGF(single(['AsV', 'AsW', 'cbs', 'cs', 'lams'][0] if False else n0)), single(n1)) != 0:
            pass
for _ in range(2):
    f0, f1 = rsec(['AsV', 'AsW', 'cs', 'cbs', 'lams'], 2), rsec(['AsV', 'AsW', 'cs', 'cbs', 'lams'], 2)
    iso &= pairing(QGF(f0), QGF(f1)) == 0
rec('P7 <QGF e, QGF e\'> = 0 (Im QGF isotropic)', iso)
json.dump({k: str(v) for k, v in RES.items()}, open('item1_position.json', 'w'), indent=1)
