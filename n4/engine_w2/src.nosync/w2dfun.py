"""Lane W2: densities (w2dens.PF) of the frame-Psi generator functionals, built from the ENGINE's own canonical term
functions (qa_s1 / hk2: the very vertices of the defect cycles), so that tree and loop share one definition.
A canonical term (types [t1, t2], fn) is a scaled (x2) vertex function: coefficient of the odd leg parameters in leg
order; the density block is blk(k1, k2)[i, j] = fn(unit pols, [k1, k2])[(i, colour 0), (j, colour 0)] / 2.
Generators at the vertex point y (position monomials explicit):
  P_b      : even(a = b)                                     (+ the cbar term of hk2.even_terms56)
  Delta    : even(dv = 8) + sum_mu y^mu even(a = 2 e_mu)
  M_Om     : even(om = Om^T) + sum_n y^n even(a = Om[:, n])    (v = Om x)
  R_r      : even(Wperp = r)
  K_b      : sum_r y^r even(om^(r), dv^(r)) + sum_{r<=s} y^r y^s even(a^(rs)) + s_{K_b}Psi
  xi       : T1..T4 (+ T1cb): quadratic part
  eta      : s0(eta) + sum_mu y^mu S_2(rho(e_mu) eta)"""
import numpy as np
import hk2 as H
import w2dens as D
import w2eng as WE
S1 = H.S1
CD = H.C.D
SB = [np.asarray(m) for m in S1.SB]
SS = [np.asarray(m) for m in S1.SS]
I4 = np.eye(4)


def _ident(t):
    sz = H.SIZE56[t]
    return np.eye(sz, dtype=complex).reshape((sz,) + H.SHAPE56[t])


_IDENT = {}


def ident(t):
    if t not in _IDENT:
        _IDENT[t] = _ident(t)
    return _IDENT[t]


def _cidx(t):
    n = D.DIM[t]
    return [c * CD for c in range(n)] if len(H.SHAPE56[t]) == 2 else [0]


def from_terms(terms, mono=(), F=None):
    """PF from canonical quadratic terms {name: ([t1,t2], fn)}"""
    F = D.PF() if F is None else F
    for nm, (types, fn) in terms.items():
        if len(types) != 2:
            continue
        t1, t2 = types
        i1, i2 = _cidx(t1), _cidx(t2)
        fac = 0.25 if t1 == t2 else 0.5          # identical slots: the canonical function is the full symmetrised one
        def blk(k1, k2, fn=fn, t1=t1, t2=t2, i1=i1, i2=i2, fac=fac):
            k1 = np.zeros(10, complex) + np.concatenate([np.asarray(k1, complex)[:4], np.zeros(6)])
            k2 = np.zeros(10, complex) + np.concatenate([np.asarray(k2, complex)[:4], np.zeros(6)])
            out = fn([ident(t1), ident(t2)], [k1, k2])
            return fac * np.asarray(out)[np.ix_(i1, i2)]
        F.add(mono, t1, t2, blk)
    return F


# ------------------------------------------------------------------------------------------------ generators
def S_P(b, slots=('A', 'l', 'c')):
    return from_terms(S1.even_terms(a=np.asarray(b, dtype=float), slots=slots))


def S_even_at(a=None, om=None, dv=0.0, slots=('A', 'l', 'c'), Wperp=None, mono=(), F=None):
    return from_terms(S1.even_terms(a=a, om=om, dv=dv, slots=slots, Wperp=Wperp), mono=mono, F=F)


def S_Delta(slots=('A', 'l', 'c')):
    F = S_even_at(dv=8.0, slots=slots)
    for mu in range(4):
        F = S_even_at(a=2 * I4[mu], slots=slots, mono=(mu,), F=F)
    return F


def S_M(Om, slots=('A', 'l', 'c')):
    Om = np.asarray(Om, dtype=float)
    F = S_even_at(om=Om.T, slots=slots)
    for n in range(4):
        if np.any(Om[:, n]):
            F = S_even_at(a=Om[:, n], slots=slots, mono=(n,), F=F)
    return F


def S_R(Rm, slots=('A', 'l', 'c')):
    return S_even_at(Wperp=np.asarray(Rm, dtype=float), slots=slots)


def K_taylor(b):
    b = np.asarray(b, dtype=float)
    lin = {}
    for r in range(4):
        om = np.array([[2 * (r == m) * b[n] - 2 * b[m] * (n == r) for n in range(4)] for m in range(4)], dtype=float)
        lin[r] = (om, float(-8 * b[r]))
    quad = {}
    E4 = np.eye(4)
    for r in range(4):
        for s in range(r, 4):
            c = (r == s) * b - b[r] * E4[s] - b[s] * E4[r]
            quad[(r, s)] = c if r == s else 2 * c
    return lin, quad


def S_K(b, slots=('A', 'l', 'c'), sK=True):
    lin, quad = K_taylor(b)
    F = D.PF()
    for r, (om, dv) in lin.items():
        F = S_even_at(om=om, dv=dv, slots=slots, mono=(r,), F=F)
    for (r, s), a in quad.items():
        F = S_even_at(a=a, slots=slots, mono=(r, s), F=F)
    if sK and H.STATE['mode'] == 'new':
        F = from_terms(H.sK_term(b), F=F)
    return F


def S_xi(xi, which=('T1', 'T2', 'T3', 'T4')):
    return from_terms(S1.odd_terms(np.asarray(xi, dtype=complex), which))


def s0(eta):
    return from_terms(S1.s0_term(np.asarray(eta, dtype=complex)))


def S_eta(eta, which=('T1', 'T2', 'T3', 'T4'), with_s0=True):
    eta = np.asarray(eta, dtype=complex)
    F = s0(eta) if with_s0 else D.PF()
    for mu in range(4):
        F = from_terms(S1.odd_terms(SS[mu] @ eta, which), mono=(mu,), F=F)
    return F


def S2_pair(Q1, Q2, cbcb=True):
    return from_terms(WE.s2_terms(Q1, Q2, cbcb))


def S2_xieta(xi, eta, cbcb=True):
    F = D.PF()
    for mu in range(4):
        F = from_terms(WE.s2_terms(xi, SS[mu] @ np.asarray(eta, dtype=complex), cbcb), mono=(mu,), F=F)
    return F


def u0(eta):
    """int (rho(A|_V) eta, lam^*)"""
    eta = np.asarray(eta, dtype=complex)
    Y = np.zeros((10, 16), dtype=complex)
    for M in range(4):
        Y[M] = SS[M] @ eta
    F = D.PF()
    F.add((), 'A', 'ls', D.const_blk(Y))
    return F


def sector(F, d):
    """sector part of a generator functional: 'perp' (A_perp, A*_perp), 'lam', 'V' (A_V, A*_V and c, c*), 'cb', 'VPsi'"""
    out = D.PF()
    for mono, terms in F.d.items():
        for (s1, s2, blk) in terms:
            if d == 'lam' and (s1, s2) == ('l', 'ls'):
                out.add(mono, s1, s2, blk)
            elif d in ('perp', 'V', 'VPsi') and (s1, s2) == ('A', 'As'):
                rng = slice(4, 10) if d == 'perp' else slice(0, 4)
                def b(k1, k2, blk=blk, rng=rng):
                    M = np.zeros((10, 10), dtype=complex); M[rng, rng] = blk(k1, k2)[rng, rng]
                    return M
                out.add(mono, s1, s2, b)
            elif d in ('V', 'VPsi') and (s1, s2) == ('c', 'cs'):
                out.add(mono, s1, s2, blk)
            elif d in ('cb', 'VPsi') and (s1, s2) == ('cb', 'cbs'):
                out.add(mono, s1, s2, blk)
            elif d == 'VPsi' and (s1, s2) == ('cb', 'A'):          # s_{K_b}Psi: closed only together with V and cbar
                out.add(mono, s1, s2, blk)
    return out
