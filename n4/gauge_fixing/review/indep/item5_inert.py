"""
Claim 5 (migration plan): which old results survive.  Test of an alternative that the deliverables do not discuss:
the INERT extension (cbar, cbar^* not acted on by any generator, S^(2)' = S^(2)), which the authors' own checks
show solves the equivariant master equation ('Psi, inert cbar, gamma2=0: all components vanish').
With it, S^(k)_Psi = S^(k) o j for all k >= 1, so every vertex of the equivariant theory is a pullback.
Checked here in position space (own operators), for P, M, Delta, K:
  (i)  j o x._inert = v._former o j       (j intertwines the frame-Psi action with the former action)
  (ii) j (QGF G x._inert QGF G) j^dag = QGF_former G v. QGF_former G  for the NON-commuting scalar G = 1 - d^2:
       the former composite kernels (nonzero, 'proportional to (QGF)^2') are exactly the push-forwards of the
       inert-extension line kernels of the admissible operator QGF;
  (iii) for the weight-2 extension of the deliverables the same push-forward vanishes for P, M, Delta.
Gauge sector + scalars + spinors, generic sections.
"""
import json
import sympy as sp
import myclifford as MC

X = sp.symbols('x1:5', real=True)
half = sp.Rational(1, 2)
R, Rs, P16, _ = MC.blocks()
NAMES = ['AV', 'AW', 'c', 'cb', 'lam', 'AsV', 'AsW', 'cs', 'cbs', 'lams']
MIN = ['AV', 'AW', 'c', 'lam', 'AsV', 'AsW', 'cs', 'lams']
DIM = {'AV': 4, 'AW': 6, 'c': 1, 'cb': 1, 'lam': 16, 'AsV': 4, 'AsW': 6, 'cs': 1, 'cbs': 1, 'lams': 16}
b = [1, -2, 1, 3]
om = sp.zeros(4, 4)
om[0, 1], om[1, 0], om[2, 3], om[3, 2], om[0, 3], om[3, 0] = 1, -1, 2, -2, 1, -1
xx = sum(t * t for t in X)
GENS = {'P': [sp.Integer(t) for t in b], 'M': [sp.expand(sum(om[m, n] * X[n] for n in range(4))) for m in range(4)],
        'D': [2 * X[m] for m in range(4)], 'K': [sp.expand(xx * b[m] - 2 * sum(b[n] * X[n] for n in range(4)) * X[m]) for m in range(4)]}


def zs():
    return {n: [sp.Integer(0)] * DIM[n] for n in NAMES}


def addS(a, c, s=1):
    return {n: [sp.expand(x + s * y) for x, y in zip(a[n], c[n])] for n in NAMES}


def div(v):
    return sp.expand(sum(sp.diff(v[m], X[m]) for m in range(4)))


def vf(v, f):
    return sp.expand(sum(v[m] * sp.diff(f, X[m]) for m in range(4)))


def grad(f):
    return [sp.diff(f, t) for t in X]


def dstar(w):
    return sp.expand(-sum(sp.diff(w[m], X[m]) for m in range(4)))


def dsl_s(lams):
    out = sp.zeros(16, 1)
    for m in range(4):
        out += Rs[m] * sp.Matrix([sp.diff(x, X[m]) for x in lams])
    return [sp.expand(x) for x in out]


def rho2(dvf, A_, B_):
    out = sp.zeros(16, 16)
    for m in range(4):
        for n in range(m + 1, 4):
            if dvf[m][n] != 0:
                out += dvf[m][n] * (A_[m] * B_[n])
    return out


def vdot(v, e, cbar):
    """cbar = 'w2' (weight-2 action, deliverables) or 'inert'."""
    dv = div(v)
    o = zs()
    o['AV'] = [sp.expand(vf(v, e['AV'][m]) + sum(e['AV'][n] * sp.diff(v[n], X[m]) for n in range(4))) for m in range(4)]
    o['AW'] = [sp.expand(vf(v, x) + sp.Rational(1, 4) * dv * x) for x in e['AW']]
    o['c'] = [vf(v, e['c'][0])]
    dvf = [[sp.expand(sp.diff(v[n], X[m]) - sp.diff(v[m], X[n])) for n in range(4)] for m in range(4)]
    lam = sp.Matrix(e['lam'])
    o['lam'] = [sp.expand(x) for x in (sp.Matrix([vf(v, y) for y in e['lam']]) + sp.Rational(1, 4) * rho2(dvf, Rs, R) * lam + sp.Rational(3, 8) * dv * lam)]
    o['AsV'] = [sp.expand(vf(v, e['AsV'][m]) + dv * e['AsV'][m] - sum(sp.diff(v[m], X[n]) * e['AsV'][n] for n in range(4))) for m in range(4)]
    o['AsW'] = [sp.expand(vf(v, x) + sp.Rational(3, 4) * dv * x) for x in e['AsW']]
    o['cs'] = [sp.expand(vf(v, e['cs'][0]) + dv * e['cs'][0])]
    lams = sp.Matrix(e['lams'])
    o['lams'] = [sp.expand(x) for x in (sp.Matrix([vf(v, y) for y in e['lams']]) + sp.Rational(1, 4) * rho2(dvf, R, Rs) * lams + sp.Rational(5, 8) * dv * lams)]
    if cbar == 'w2':
        o['cb'] = [sp.expand(vf(v, e['cb'][0]) + half * dv * e['cb'][0])]
        o['cbs'] = [sp.expand(vf(v, e['cbs'][0]) + half * dv * e['cbs'][0])]
    return o


def Nop(e):
    o = zs()
    o['AsV'] = [-x for x in grad(e['cb'][0])]
    o['cbs'] = [dstar(e['AV'])]
    return o


def xdot(v, e, cbar):
    f = addS(e, Nop(e))
    g = vdot(v, f, cbar)
    return addS(g, Nop(g), -1)


def QGF(e):
    o = zs()
    o['AV'] = [-2 * x for x in e['AsV']]
    o['AW'] = [-2 * x for x in e['AsW']]
    o['lam'] = [-x for x in dsl_s(e['lams'])]
    o['c'] = [e['cbs'][0]]
    o['cb'] = [-e['cs'][0]]
    return o


def QGF_old(e):
    o = zs()
    o['AV'] = [-2 * x for x in e['AsV']]
    o['AW'] = [-2 * x for x in e['AsW']]
    o['lam'] = [-x for x in dsl_s(e['lams'])]
    o['c'] = [-dstar(e['AV'])]                       # A -> -d^*(A|_V)
    o['AsV'] = [x for x in grad(e['cs'][0])]          # c^* -> d c^*
    return o


def Gs(e):
    return {n: [sp.expand(x - sum(sp.diff(x, t, 2) for t in X)) for x in e[n]] for n in NAMES}


def j(e):
    """j = pr o Phi: (.., A^*|_V - d cbar, ..), cbar, cbar^* forgotten."""
    f = addS(e, Nop(e))
    f['cb'] = [sp.Integer(0)]
    f['cbs'] = [sp.Integer(0)]
    return f


def jdag(e):
    """j^dag = Phi^{-1} iota: e -> e - d^*e_A in the slot of cbar^* (e has no cbar, cbar^*)."""
    return addS(e, Nop(e), -1)


def gen_section(slots, tag='f'):
    e = zs()
    k = 0
    for n in NAMES:
        if n in slots:
            e[n] = [sp.Function('%s%d' % (tag, k + i))(*X) for i in range(DIM[n])]
        k += DIM[n]
    return e


def iszero(e):
    return all(sp.simplify(x) == 0 for n in NAMES for x in e[n])


RES = {}


def rec(k, v):
    RES[k] = str(v)
    print(k, ':', v, flush=True)


Eall = gen_section(NAMES)
Emin = gen_section(MIN)
for k, v in GENS.items():
    lhs = j(xdot(v, Eall, 'inert'))
    rhs = vdot(v, j(Eall), 'inert')
    rec('I1 j o x._inert = v._former o j along %s' % k, iszero(addS(lhs, rhs, -1)))
for k, v in GENS.items():
    L = j(QGF(Gs(xdot(v, QGF(Gs(jdag(Emin))), 'inert'))))
    Rr = QGF_old(Gs(vdot(v, QGF_old(Gs(Emin)), 'inert')))
    rec('I2 j (QGF G x._inert QGF G) j^dag = QGF_old G v. QGF_old G along %s ; former composite nonzero' % k, (iszero(addS(L, Rr, -1)), not iszero(Rr)))
for k in ('P', 'M', 'D'):
    v = GENS[k]
    L2 = j(QGF(Gs(xdot(v, QGF(Gs(jdag(Emin))), 'w2'))))
    rec('I3 weight-2 extension: push-forward of the line kernel vanishes along %s' % k, iszero(L2))
json.dump(RES, open('item5_inert.json', 'w'), indent=1)
