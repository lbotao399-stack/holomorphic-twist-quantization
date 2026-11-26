"""
Independent check of claim 4 (equivariant extension to the antighost) by operator calculus, a method different from
the authors' jet engine (bvjet.py).

Bracket (derived from {f,g} = Delta_0(fg) - Delta_0(f)g - (-1)^|f| f Delta_0(g), K_0 = -delta x inverse pairing):
for one pair with even member s (= cbar^*) and odd member theta (= cbar), left Euler-Lagrange derivatives,
   {F,G} = int [ (E_theta F, E_s G) + (-1)^{|F|} (E_s F, E_theta G) ].
(The same formula reproduces, on the pair (c^*,c), the known identity {int(dc,A^*), -int(iota_u A,c^*)} = int(u(c),c^*)
 used in Chapter 2; checked by hand in the report.)  For quadratic functionals in the cbar sector:
   S_nm = -1/4 int (s,s):  E_s = -1/2 s,  E_theta = 0
   S1(v) = -int (v.theta, s) = -int (s, v.theta):  E_s = -v.theta,  E_theta = -(v.)^dag s = v.s   (v. skew, weight 2)
   S2(u) = gamma int (theta, u(theta)) = gamma int (theta, u.theta):  E_theta = 2 gamma u.theta,  E_s = 0
Component equations (Lemma c2-components) in the cbar sector reduce to:
   arity 1         {S_nm,S1(v)} = -1/2 int (s, v.s)                         = 0  <=> v. skew
   arity 2 (ev,ev) {S1(v),S1(w)} + S1([v,w]) = int (s, ([v.,w.] - [v,w].) theta) = 0  <=> [v.,w.] = [v,w].
   arity 2 (od,od) {S_nm,S2(u)} + S1(u) = -(gamma+1) int (s, u.theta)          = 0  <=> gamma = -1
   arity 3 (ev,od,od)  int (theta, ([v,u23] - u_{[v,e2],e3} - u_{e2,[v,e3]}).theta) = 0 <=> super-Jacobi for u
   arity 4         {S2,S2} = 0 (no s)
The script verifies: skewness of v. (exact Gaussian integrals), [v.,w.] = [v,w]. on test functions, super-Jacobi for
u = Gamma(eps1,eps2)|_V with my own Cl(10) realisation and conformal Killing spinors, the formula
s_v Psi = -1/2 int (cbar, iota_{grad div v} A|_V) (Euler-Lagrange derivatives of the difference), the operator
identity [v.', N] = (s_v Psi). in position space, [x., QGF] for Delta and K on all slots (gauge, scalars, spinors),
[x., Q] = 0, and the line-kernel identity P* x. P* = P* (s_x Psi). P* with a non-commuting scalar G.
"""
import random, itertools, json
import sympy as sp
import myclifford as MC
from sympy.calculus.euler import euler_equations

X = sp.symbols('x1:5', real=True)
half = sp.Rational(1, 2)
R, Rs, P16, _ = MC.blocks()
RES = {}


def rec(k, v):
    RES[k] = str(v)
    print(k, ':', v, flush=True)


b = [1, -2, 1, 3]
b2 = [2, 1, -1, 0]
om = sp.zeros(4, 4)
om[0, 1], om[1, 0], om[2, 3], om[3, 2], om[0, 3], om[3, 0] = 1, -1, 2, -2, 1, -1
xx = sum(t * t for t in X)
GENS = {
    'P': [sp.Integer(t) for t in b],
    'M': [sp.expand(sum(om[m, n] * X[n] for n in range(4))) for m in range(4)],
    'D': [2 * X[m] for m in range(4)],
    'K': [sp.expand(xx * b[m] - 2 * sum(b[n] * X[n] for n in range(4)) * X[m]) for m in range(4)],
    'K2': [sp.expand(xx * b2[m] - 2 * sum(b2[n] * X[n] for n in range(4)) * X[m]) for m in range(4)],
}


def div(v):
    return sp.expand(sum(sp.diff(v[m], X[m]) for m in range(4)))


def vf(v, f):
    return sp.expand(sum(v[m] * sp.diff(f, X[m]) for m in range(4)))


def vbr(v, w):
    return [sp.expand(vf(v, w[m]) - vf(w, v[m])) for m in range(4)]


def is_ckv(v):
    return all(sp.expand(sp.diff(v[n], X[m]) + sp.diff(v[m], X[n]) - (half * div(v) if m == n else 0)) == 0 for m in range(4) for n in range(4))


rec('Q0 all test fields are conformal Killing', all(is_ckv(v) for v in GENS.values()))


def wdot(v, f, w=2):
    return sp.expand(vf(v, f) + sp.Rational(w, 4) * div(v) * f)


# ---------------- skewness of v. (weight 2) by exact Gaussian integrals
def gint(expr):
    expr = sp.expand(expr * sp.exp(2 * xx))
    poly = sp.Poly(expr, *X)
    tot = 0
    for mon, cf in poly.terms():
        v = cf
        for n in mon:
            if n % 2:
                v = 0
                break
            v *= sp.gamma(sp.Rational(n + 1, 2)) / 2 ** sp.Rational(n + 1, 2)
        tot += v
    return sp.simplify(tot)


random.seed(3)


def rp(deg=2):
    mons = [m for m in itertools.product(range(deg + 1), repeat=4) if sum(m) <= deg]
    return sp.expand(sum(random.randint(-3, 3) * sp.Mul(*[X[i] ** m[i] for i in range(4)]) for m in random.sample(mons, 5)))


gs = sp.exp(-xx)
ok = True
okw = {}
for k, v in GENS.items():
    f, g = rp() * gs, rp() * gs
    ok &= gint(wdot(v, f) * g + f * wdot(v, g)) == 0
    for w in (0, 1, 3):
        okw.setdefault(w, False)
        okw[w] |= gint(wdot(v, f, w) * g + f * wdot(v, g, w)) != 0
rec('Q1 arity 1: v. (weight 2) skew-adjoint for P,M,Delta,K,K2 (so {S_nm,S1(v)} = 0)', ok)
rec('Q1neg weights 0,1,3 are not skew for some generator (the weight 2 is forced by S_nm)', okw)

# ---------------- [v.,w.] = [v,w]. on test functions
F = sp.Function('f')(*X)
ok = True
for a, c in itertools.combinations(GENS, 2):
    v, w = GENS[a], GENS[c]
    lhs = sp.expand(wdot(v, wdot(w, F)) - wdot(w, wdot(v, F)))
    rhs = wdot(vbr(v, w), F)
    ok &= sp.simplify(lhs - rhs) == 0
rec('Q2 arity 2 even-even: [v.,w.] = [v,w]. (weight 2) for all pairs of P,M,Delta,K,K2', ok)

# ---------------- conformal Killing spinors, even-odd bracket, u = Gamma(eps1,eps2)|_V, super-Jacobi
def killing(xi, eta):
    e = sp.Matrix(xi)
    for m in range(4):
        e += X[m] * (Rs[m] * sp.Matrix(eta))
    return e.applyfunc(sp.expand)


def rho2form_Sigma(w):
    out = sp.zeros(16, 16)
    for m in range(4):
        for n in range(m + 1, 4):
            if w[m][n] != 0:
                out += w[m][n] * (Rs[m] * R[n])
    return out


def evenodd(v, eps):
    dv = [[sp.expand(sp.diff(v[n], X[m]) - sp.diff(v[m], X[n])) for n in range(4)] for m in range(4)]
    out = sp.zeros(16, 1)
    for m in range(4):
        out += v[m] * eps.diff(X[m])
    out += sp.Rational(1, 4) * rho2form_Sigma(dv) * eps - sp.Rational(1, 8) * div(v) * eps
    return out.applyfunc(sp.expand)


def is_killing_form(e):
    """e(x) = xi + rho(x) eta for constant xi, eta?"""
    xi = e.subs({t: 0 for t in X})
    lin = (e - xi).applyfunc(sp.expand)
    if any(sp.diff(x, t, 2) != 0 for x in lin for t in X) or any(sp.diff(sp.diff(x, X[0]), t) != 0 for x in lin for t in X):
        return False
    eta = (R[0] * lin.diff(X[0])).applyfunc(sp.expand)
    return (killing(list(xi), list(eta)) - e).applyfunc(sp.expand).is_zero_matrix


def u_of(e1, e2):
    return [sp.expand(x) for x in MC.Gamma(list(e1), list(e2))[:4]]


def rspin():
    return [random.choice([-2, -1, 0, 1, 2]) for _ in range(16)]


Z = [0] * 16
odd = {'xi': (rspin(), Z), 'xi2': (rspin(), Z), 'eta': (Z, rspin()), 'eta2': (Z, rspin())}
EPS = {k: killing(*v) for k, v in odd.items()}
okk = all(is_killing_form(evenodd(v, e)) for v in GENS.values() for e in EPS.values())
rec('Q3 [v, eps] (Definition c2-bracket, my realisation) is again a conformal Killing spinor', okk)
okJ = True
for vk, v in GENS.items():
    for (k2, k3) in [('xi', 'xi2'), ('xi', 'eta'), ('eta', 'eta2'), ('xi2', 'eta2')]:
        e2, e3 = EPS[k2], EPS[k3]
        lhs = [sp.expand(a + c) for a, c in zip(u_of(evenodd(v, e2), e3), u_of(e2, evenodd(v, e3)))]
        rhs = vbr(v, u_of(e2, e3))
        okJ &= all(sp.expand(a - c) == 0 for a, c in zip(lhs, rhs))
rec('Q4 arity 3: u_{[v,e2],e3} + u_{e2,[v,e3]} = [v, u_{e2 e3}] for v in P,M,Delta,K,K2 and Q,S pairs', okJ)
rec('Q4b u_{xi,eta} is conformal Killing; u_{eta,eta2} is special conformal', (is_ckv(u_of(EPS['xi'], EPS['eta'])), is_ckv(u_of(EPS['eta'], EPS['eta2']))))
# arity-2 odd-odd: the cbar-sector equation is -(gamma+1) int (s, u.theta); u nonzero for these pairs
rec('Q5 u nonzero on (xi,xi2),(xi,eta),(eta,eta2) => gamma = -1 forced',
    [any(sp.expand(x) != 0 for x in u_of(EPS[a], EPS[c])) for a, c in [('xi', 'xi2'), ('xi', 'eta'), ('eta', 'eta2')]])
# rank-one xi: Gamma(xi,xi) = 0 in all ten components (twist, cbar cbar vertex absent)
# S_+ (x) W in my realisation: +1 eigenspace of chi = rho(e1e2e3e4) on Sigma
G32 = MC.gammas()
chi32 = G32[0] * G32[1] * G32[2] * G32[3]
plus, minus = MC.chiral_bases()
chiS = sp.Matrix(16, 16, lambda a_, c_: chi32[plus[a_], plus[c_]])
ev = chiS.eigenvects()
Splus = [vec for val, mult, vecs in ev if val == 1 for vec in vecs]
# rank one elements u (x) z: pick a vector annihilated by rho(e1 + i e2) restricted (a null spinor in S_+ (x) W)
Gm = [sp.Matrix(R[m]) for m in range(10)]
vecs = sp.Matrix.hstack(*Splus)
# candidate: the S_+ (x) W subspace has dim 8 = 2 x 4; Gamma(xi,xi)=0 iff xi pure in this sense; search basis vectors
cands = []
for col in range(vecs.shape[1]):
    x = vecs[:, col]
    if all(sp.expand(c) == 0 for c in MC.Gamma(list(x), list(x))):
        cands.append(col)
rec('Q6 S_+ (x) W basis elements with Gamma(xi,xi)=0 in all ten components (rank-one exist)', len(cands) > 0)

# ---------------- s_v Psi formula via Euler-Lagrange derivatives (cbar, A treated as commuting functions:
#                   the functional is bilinear in one odd and one even field)
cb = sp.Function('cb')(*X)
A = [sp.Function('A%d' % m)(*X) for m in range(4)]


def LvA(v):
    return [sp.expand(vf(v, A[m]) + sum(A[n] * sp.diff(v[n], X[m]) for n in range(4))) for m in range(4)]


def dstar(w):
    return -sum(sp.diff(w[m], X[m]) for m in range(4))


okS = True
for k, v in GENS.items():
    dens = -(sum(LvA(v)[m] * sp.diff(cb, X[m]) for m in range(4)) + wdot(v, cb) * dstar(A))
    gd = [sp.diff(div(v), t) for t in X]
    pred = -half * cb * sum(gd[m] * A[m] for m in range(4))
    diff_ = sp.expand(dens - pred)
    eqs = euler_equations(diff_, [cb] + A, X)
    okS &= all(sp.simplify(e.lhs) == 0 for e in eqs)
rec('Q7 s_v Psi = -int((v.A,d cbar)+(v.cbar,d^*A)) = -1/2 int (cbar, iota_{grad div v} A|_V) mod total derivatives (P,M,D,K,K2)', okS)
rec('Q7b grad div v for K_b equals -8 b  =>  s_K Psi = 4 int (cbar, iota_b A|_V)', [sp.diff(div(GENS['K']), t) for t in X] == [-8 * t for t in b])

# ---------------- position-space operators on all slots for the generator commutators
NAMES = ['AV', 'AW', 'c', 'cb', 'lam', 'AsV', 'AsW', 'cs', 'cbs', 'lams']
DIM = {'AV': 4, 'AW': 6, 'c': 1, 'cb': 1, 'lam': 16, 'AsV': 4, 'AsW': 6, 'cs': 1, 'cbs': 1, 'lams': 16}
PARI = {'AV': 0, 'AW': 0, 'c': 1, 'cb': 1, 'lam': 1, 'AsV': 1, 'AsW': 1, 'cs': 0, 'cbs': 0, 'lams': 0}


def zs():
    return {n: [sp.Integer(0)] * DIM[n] for n in NAMES}


def addS(a, c, s=1):
    return {n: [sp.expand(x + s * y) for x, y in zip(a[n], c[n])] for n in NAMES}


def scaleS(a, f):
    return {n: [sp.expand(f * x) for x in a[n]] for n in NAMES}


def grad(f):
    return [sp.diff(f, t) for t in X]


def dsl(lam):
    out = sp.zeros(16, 1)
    for m in range(4):
        out += R[m] * sp.Matrix([sp.diff(x, X[m]) for x in lam])
    return [sp.expand(x) for x in out]


def dsl_s(lams):
    out = sp.zeros(16, 1)
    for m in range(4):
        out += Rs[m] * sp.Matrix([sp.diff(x, X[m]) for x in lams])
    return [sp.expand(x) for x in out]


def lap(f):
    return sp.expand(-sum(sp.diff(f, t, 2) for t in X))


def Qp(e):
    o = zs()
    o['AV'] = [-x for x in grad(e['c'][0])]
    o['AsV'] = [sp.expand(-half * (-sum(sp.diff(sp.diff(e['AV'][m], X[n]) - sp.diff(e['AV'][n], X[m]), X[n]) for n in range(4)))) for m in range(4)]
    o['AsW'] = [-half * lap(x) for x in e['AW']]
    o['cs'] = [sp.expand(dstar(e['AsV']))]
    o['lams'] = dsl(e['lam'])
    o['cb'] = [-half * e['cbs'][0]]
    return o


def Nop(e):
    o = zs()
    o['AsV'] = [-x for x in grad(e['cb'][0])]
    o['cbs'] = [sp.expand(dstar(e['AV']))]
    return o


def QPsi(e):
    f = addS(e, Nop(e))
    g = Qp(f)
    return addS(g, Nop(g), -1)


def QGF(e):
    o = zs()
    o['AV'] = [-2 * x for x in e['AsV']]
    o['AW'] = [-2 * x for x in e['AsW']]
    o['lam'] = [-x for x in dsl_s(e['lams'])]
    o['c'] = [e['cbs'][0]]
    o['cb'] = [-e['cs'][0]]
    return o


def vdotC(v, e):
    """Costello-frame action v.' of a conformal Killing field on all slots (Definition c7-vdot, Lemma c7-weights,
    Definition c3-equiv); antifield actions determined by <v.e0,e1> + <e0,v.e1> = 0 (checked below)."""
    dv = div(v)
    o = zs()
    o['AV'] = [sp.expand(vf(v, e['AV'][m]) + sum(e['AV'][n] * sp.diff(v[n], X[m]) for n in range(4))) for m in range(4)]
    o['AW'] = [sp.expand(vf(v, x) + sp.Rational(1, 4) * dv * x) for x in e['AW']]
    o['c'] = [vf(v, e['c'][0])]
    o['cb'] = [wdot(v, e['cb'][0], 2)]
    dvf = [[sp.expand(sp.diff(v[n], X[m]) - sp.diff(v[m], X[n])) for n in range(4)] for m in range(4)]
    Sp = rho2form_Sigma(dvf)
    lam = sp.Matrix(e['lam'])
    o['lam'] = [sp.expand(x) for x in (sp.Matrix([vf(v, y) for y in e['lam']]) + sp.Rational(1, 4) * Sp * lam + sp.Rational(3, 8) * dv * lam)]
    o['AsV'] = [sp.expand(vf(v, e['AsV'][m]) + dv * e['AsV'][m] - sum(sp.diff(v[m], X[n]) * e['AsV'][n] for n in range(4))) for m in range(4)]
    o['AsW'] = [sp.expand(vf(v, x) + sp.Rational(3, 4) * dv * x) for x in e['AsW']]
    o['cs'] = [sp.expand(vf(v, e['cs'][0]) + dv * e['cs'][0])]
    o['cbs'] = [wdot(v, e['cbs'][0], 2)]
    # Sigma^*: spin part from skewness of rho(two-form) for the pairing, weight 5/2
    Sps = sp.zeros(16, 16)
    for m in range(4):
        for n in range(m + 1, 4):
            if dvf[m][n] != 0:
                Sps += dvf[m][n] * (R[m] * Rs[n])
    lams = sp.Matrix(e['lams'])
    o['lams'] = [sp.expand(x) for x in (sp.Matrix([vf(v, y) for y in e['lams']]) + sp.Rational(1, 4) * Sps * lams + sp.Rational(5, 8) * dv * lams)]
    return o


def xdot(v, e):
    f = addS(e, Nop(e))
    g = vdotC(v, f)
    return addS(g, Nop(g), -1)


def Yop(v, e):
    """operator of s_v Psi = -1/2 int (cbar, iota_{grad div v} A): cbar -> 1/2 grad div v cbar (A^*), A -> -1/2 iota A (cbar^*)."""
    gd = grad(div(v))
    o = zs()
    o['AsV'] = [sp.expand(half * gd[m] * e['cb'][0]) for m in range(4)]
    o['cbs'] = [sp.expand(-half * sum(gd[m] * e['AV'][m] for m in range(4)))]
    return o


def gen_section(tag='f'):
    e = zs()
    k = 0
    for n in NAMES:
        e[n] = [sp.Function('%s%d' % (tag, k + i))(*X) for i in range(DIM[n])]
        k += DIM[n]
    return e


def iszero(e):
    return all(sp.simplify(x) == 0 for n in NAMES for x in e[n])


def gcomm(Aop, pa, Bop, pb, e):
    return addS(Aop(Bop(e)), Bop(Aop(e)), -((-1) ** (pa * pb)))


E = gen_section()
# duality of the Costello-frame action (antifield weights) by Gaussian integrals on polynomial x Gaussian sections
def pairing(e0, e1):
    s = 0
    for a_, c_ in [('AV', 'AsV'), ('AW', 'AsW'), ('cs', 'c'), ('cbs', 'cb')]:
        s += sum(x * y for x, y in zip(e0[a_], e1[c_])) - sum(x * y for x, y in zip(e0[c_], e1[a_]))
    for ia in range(16):
        for ib in range(16):
            if P16[ia, ib] != 0:
                s += P16[ia, ib] * (e1['lam'][ia] * e0['lams'][ib] - e0['lam'][ia] * e1['lams'][ib])
    return gint(s)


def rsecG(slots):
    e = zs()
    for n in slots:
        e[n] = [sp.expand(rp(1) * gs) for _ in range(DIM[n])]
    return e


okd = True
for vk in ('D', 'K'):
    v = GENS[vk]
    for n0, n1 in [('AV', 'AsV'), ('AW', 'AsW'), ('c', 'cs'), ('cb', 'cbs'), ('lam', 'lams')]:
        e0, e1 = rsecG([n0]), rsecG([n1])
        okd &= sp.simplify(pairing(vdotC(v, e0), e1) + pairing(e0, vdotC(v, e1))) == 0
rec('Q8 Costello-frame v.\' preserves the pairing on every pair (Delta, K)', okd)
okY = True
for vk in ('P', 'M', 'D', 'K'):
    v = GENS[vk]
    comm = addS(vdotC(v, Nop(E)), Nop(vdotC(v, E)), -1)
    okY &= iszero(addS(comm, Yop(v, E), -1))
rec('Q9 [v.\', N] = operator of s_v Psi (P, M, Delta, K)', okY)
okQ = True
for vk in ('D', 'K'):
    v = GENS[vk]
    okQ &= iszero(gcomm(lambda e: xdot(v, e), 0, QPsi, 1, E))
rec('Q10 [x., Q] = 0 in frame Psi on all slots (Delta, K)', okQ)
# [Delta., QGF] = -4 QGF
v = GENS['D']
rec('Q11 [Delta., QGF] = -4 QGF on all slots', iszero(addS(gcomm(lambda e: xdot(v, e), 0, QGF, 1, E), scaleS(QGF(E), 4))))
# [K., QGF] = -1/2 div v QGF + 1/4 rho(d div v)|_{lambda^* -> lambda} + [Y_K, QGF]
v = GENS['K']
lhs = gcomm(lambda e: xdot(v, e), 0, QGF, 1, E)
rhs = scaleS(QGF(E), -half * div(v))
rhs = addS(rhs, gcomm(lambda e: Yop(v, e), 0, QGF, 1, E))
gd = grad(div(v))
extra = zs()
rd = sp.zeros(16, 16)
for m in range(4):
    rd += gd[m] * Rs[m]
extra['lam'] = [sp.expand(x) for x in sp.Rational(1, 4) * rd * sp.Matrix(E['lams'])]
rhs = addS(rhs, extra)
rec('Q12 [K., QGF] = -1/2 div v QGF + 1/4 rho(d div v)|_{lam*->lam} + [(s_K Psi)., QGF] on all slots', iszero(addS(lhs, rhs, -1)))
YK = Yop(v, E)
rec('Q12b (s_K Psi). : cbar -> -4(b,-)cbar (A^*_V), A -> 4 iota_b A (cbar^*)',
    all(sp.expand(YK['AsV'][m] + 4 * b[m] * E['cb'][0]) == 0 for m in range(4)) and sp.expand(YK['cbs'][0] - 4 * sum(b[m] * E['AV'][m] for m in range(4))) == 0)
cK = gcomm(lambda e: Yop(v, e), 0, QGF, 1, E)
okt = (all(sp.expand(cK['AV'][m] + 8 * b[m] * E['cb'][0]) == 0 for m in range(4))
       and sp.expand(cK['c'][0] + 4 * sum(b[m] * E['AV'][m] for m in range(4))) == 0
       and sp.expand(cK['cbs'][0] + 8 * sum(b[m] * E['AsV'][m] for m in range(4))) == 0
       and all(sp.expand(cK['AsV'][m] - 4 * b[m] * E['cs'][0]) == 0 for m in range(4)))
rec('Q12c [(s_K Psi).,QGF]: A->-4 iota_b A (c), cbar->-8(b,-)cbar (A_V), A^*_V->-8 iota_b A^* (cbar^*), c^*->4(b,-)c^* (A^*_V)', okt)
# translations, rotations: [x., QGF] = 0
for vk in ('P', 'M'):
    v = GENS[vk]
    rec('Q13 [x., QGF] = 0 along %s' % vk, iszero(gcomm(lambda e: xdot(v, e), 0, QGF, 1, E)))
# line kernel with a NON-commuting scalar G (1 - d^2 does not commute with Delta. or K.)
Gs = lambda e: {n: [sp.expand(x - sum(sp.diff(x, t, 2) for t in X)) for x in e[n]] for n in NAMES}
for vk in ('P', 'M', 'D', 'K'):
    v = GENS[vk]
    L = QGF(Gs(xdot(v, QGF(Gs(E)))))
    Rr = QGF(Gs(Yop(v, QGF(Gs(E)))))
    rec('Q14 QGF G x. QGF G = QGF G (s_x Psi). QGF G along %s (and = 0 for P,M,D)' % vk, (iszero(addS(L, Rr, -1)), iszero(L)))
json.dump(RES, open('item4_equivariant.json', 'w'), indent=1)
