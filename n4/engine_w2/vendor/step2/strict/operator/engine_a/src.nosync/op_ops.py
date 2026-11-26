"""Engine A (route A), operator side, task OP0: the operators x. of every generator on all slots, exact on plane waves,
and the identities of Lemma lem:op-comm and Lemma lem:op-lines (operator_theory.tex).

Representation.  An operator with polynomial coefficients in the position is an element of the Weyl algebra,
normal ordered with the positions to the left: X = sum_alpha x^alpha A_alpha(d), A_alpha a 54 x 54 matrix polynomial
in d.  On plane waves d_mu -> i p_mu, so A_alpha is stored as a matrix polynomial in p; d/d(d_mu) = -i d/dp_mu.  Product
(x^a A)(x^b B) = sum_{g <= b} binom(b, g) x^{a+b-g} (D^g A) B (generalised Leibniz rule).  Graded commutators
[X, Y] = XY - (-1)^{|X||Y|} YX.  Exact arithmetic: Gaussian-integer / small-rational matrices in complex128 checked
against exact rounding (all entries are integers or halves/quarters; comparisons with tolerance 1e-9).

Operators:
  Q, Q^GF, H: qa_e0.op_Q, op_QGF, op_H (formula operators of the manuscript, polynomials in p of degree <= 2);
  even x (Def c7-vdot) on ALL slots: v. = v^mu d_mu + 1/2 om_{mu nu} Sigma^{mu nu} + (w/4) div v, with the Weyl weights
      w = 0, 1, 3/2 (fields c, A, lam) and 4, 3, 5/2 (antifields c*, A*, lam*), the vector representation on A, A*
      ((om A)_m = om_{m n} A_n, om_{mn} the antisymmetric part of d_m v_n), the spinor representation Sigma^{mu nu} of
      qa_s1.spin on lam and its dual -(Sigma^{mu nu})^T on lam* (pairing u^T w);  R: the rotation of W_R^perp on A, A*
      and its spin lift on lam, lam*;
  odd xi: the operator read off the quadratic block of S^(1)(xi) (qa_s1), normalised by the uniform factor of its
      field arrows against the formula arrows (qa_e0.op_xi_fields, corrected sign);
  eta: sum_mu x^mu (rho(e_mu) eta). + eta^0 + Y_eta, with eta^0 = sum_mu D_mu (antifield rows of (rho(e_mu) eta).)
      (the formal adjoint of x^mu A is A^T x^mu = x^mu A^T + D_mu A^T) and Y_eta the block of s0;
  even blocks (P_b, Delta, M, R, K_b Taylor terms) are also read off the S^(1) blocks used in the tables and compared
      with the formula operators on the field rows (validation of the vertex blocks)."""
import itertools, math
from fractions import Fraction
import numpy as np
import sympy as sp
import op_common as C

E, S1, Q = C.E, C.S1, C.Q
import qa_e0 as E0

NS = E.NS
O = E.OFS
TOL = 1e-9
SLOTS = ['c', 'A', 'As', 'l', 'ls', 'cs']
WEYL_SLOT = {'c': 0.0, 'A': 1.0, 'As': 3.0, 'l': 1.5, 'ls': 2.5, 'cs': 4.0}
PARV = np.array([E.PAR[t] for t in E.TYPES for _ in range(E.SZ[t])])


def rng(t):
    return slice(O[t], O[t] + E.SZ[t])


# ------------------------------------------------------------------------------------------------ matrix polynomials in p
def padd(A, B, s=1):
    out = {k: v.copy() for k, v in A.items()}
    for k, v in B.items():
        out[k] = out[k] + s * v if k in out else s * v
    return {k: v for k, v in out.items() if np.abs(v).max() > TOL}


def pmul(A, B):
    out = {}
    for ka, va in A.items():
        for kb, vb in B.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            P = va @ vb
            out[k] = out[k] + P if k in out else P
    return {k: v for k, v in out.items() if np.abs(v).max() > TOL}


def pscale(A, c):
    return {k: c * v for k, v in A.items() if abs(c) > 0}


def pD(A, mu):
    """D_mu = d/d(d_mu) = -i d/dp_mu"""
    out = {}
    for k, v in A.items():
        if k[mu] == 0:
            continue
        kk = list(k); kk[mu] -= 1; kk = tuple(kk)
        out[kk] = out.get(kk, 0) + (-1j * k[mu]) * v
    return {k: v for k, v in out.items() if np.abs(v).max() > TOL}


def from_fun(f, deg):
    """matrix polynomial of degree <= deg in p from a function f(p) (exact multivariate interpolation on integer grid)"""
    exps = [e for e in itertools.product(range(deg + 1), repeat=4) if sum(e) <= deg]
    pts = [np.array(e, dtype=float) for e in itertools.product(range(deg + 1), repeat=4) if sum(e) <= deg]
    # Vandermonde on the simplex grid (unisolvent for total degree <= deg)
    V = np.array([[np.prod([p[m] ** e[m] for m in range(4)]) for e in exps] for p in pts])
    Vi = np.linalg.inv(V)
    vals = [f(p.astype(complex)) for p in pts]
    out = {}
    for i, e in enumerate(exps):
        M = sum(Vi[i, j] * vals[j] for j in range(len(pts)))
        M = np.round(M.real * 8) / 8 + 1j * np.round(M.imag * 8) / 8
        if np.abs(M).max() > TOL:
            out[e] = M
    # check
    for _ in range(3):
        p = np.random.default_rng(7).integers(-3, 4, 4).astype(complex)
        assert np.allclose(peval(out, p), f(p)), 'from_fun interpolation'
    return out


def peval(A, p):
    tot = np.zeros((NS, NS), complex)
    for k, v in A.items():
        tot = tot + np.prod([p[m] ** k[m] for m in range(4)]) * v
    return tot


Z4 = (0, 0, 0, 0)


# ------------------------------------------------------------------------------------------------ Weyl algebra
class W:
    """sum_alpha x^alpha A_alpha(p); parity par"""

    def __init__(self, terms=None, par=0):
        self.t = {} if terms is None else {k: v for k, v in terms.items() if v}
        self.par = par

    @staticmethod
    def const(Mpoly, par=0):
        return W({Z4: Mpoly}, par)

    def __add__(self, o):
        out = {k: dict(v) for k, v in self.t.items()}
        for k, v in o.t.items():
            out[k] = padd(out.get(k, {}), v)
        return W(out, self.par)

    def __sub__(self, o):
        return self + o.scale(-1)

    def scale(self, c):
        return W({k: pscale(v, c) for k, v in self.t.items()}, self.par)

    def __mul__(self, o):
        out = {}
        for a, A in self.t.items():
            for b, B in o.t.items():
                for gam in itertools.product(*[range(bb + 1) for bb in b]):
                    coef = 1
                    for m in range(4):
                        coef *= math.comb(b[m], gam[m])
                    DA = A
                    for m in range(4):
                        for _ in range(gam[m]):
                            DA = pD(DA, m)
                    if not DA:
                        continue
                    xe = tuple(a[m] + b[m] - gam[m] for m in range(4))
                    out[xe] = padd(out.get(xe, {}), pscale(pmul(DA, B), coef))
        return W(out, (self.par + o.par) % 2)

    def comm(self, o):
        s = (-1) ** (self.par * o.par)
        return self * o - (o * self).scale(s)

    def iszero(self):
        return all(not v for v in self.t.values())

    def maxabs(self):
        m = 0.0
        for v in self.t.values():
            for M in v.values():
                m = max(m, float(np.abs(M).max()))
        return m

    def xdeg(self):
        return max((sum(k) for k, v in self.t.items() if v), default=-1)


def X_mono(alpha):
    """multiplication by x^alpha (identity matrix)"""
    return W({tuple(alpha): {Z4: np.eye(NS, dtype=complex)}})


# ------------------------------------------------------------------------------------------------ formula operators
def Qop():
    return W.const(from_fun(E0.op_Q, 2), par=1)


def QGFop():
    return W.const(from_fun(E0.op_QGF, 1), par=1)


def Hop():
    return W.const(from_fun(E0.op_H, 2), par=0)


def _spin_mats(om):
    """spin representation matrices on lam (Sigma) and lam* (Sigma^*, dual), for an antisymmetric om (4x4 or 10x10)"""
    n = om.shape[0]
    off = 0 if n == 10 else 0
    Rl = np.zeros((16, 16), complex)
    for mu in range(n):
        for nu in range(n):
            if om[mu, nu] != 0:
                Sg, _ = S1.spin(mu, nu)
                Rl += 0.5 * om[mu, nu] * Sg
    return Rl, -Rl.T


def even_local(a, om10, dv):
    """constant-coefficient part of v. at a point: a.d + 1/2 om Sigma + (w/4) dv on every slot (om10: 10x10 antisym. on
    the vector indices M = 0..9, acting on A, A* as (om A)_M = om_{MN} A_N), as a matrix polynomial in p (degree 1)"""
    P0 = np.zeros((NS, NS), complex)
    for t in SLOTS:
        s = rng(t)
        P0[s, s] += (WEYL_SLOT[t] / 4.0) * dv * np.eye(E.SZ[t])
    P0[rng('A'), rng('A')] += om10
    P0[rng('As'), rng('As')] += om10
    Rl, Rls = _spin_mats(om10)
    P0[rng('l'), rng('l')] += Rl
    P0[rng('ls'), rng('ls')] += Rls
    out = {}
    if np.abs(P0).max() > TOL:
        out[Z4] = P0
    for mu in range(4):
        if a[mu] != 0:
            e = [0, 0, 0, 0]; e[mu] = 1
            out[tuple(e)] = (1j * a[mu]) * np.eye(NS, dtype=complex)
    return out


def om10_of(om4=None, R6=None):
    M = np.zeros((10, 10), complex)
    if om4 is not None:
        M[:4, :4] = om4
    if R6 is not None:
        M[4:, 4:] = R6
    return M


def even_from_killing(vfun_taylor):
    """v. from Taylor data {alpha: (a_alpha (4), om_alpha (4x4), dv_alpha)} of the Killing data at x = 0"""
    tot = W()
    for alpha, (a, om, dv) in vfun_taylor.items():
        tot = tot + W({tuple(alpha): even_local(np.asarray(a, dtype=complex), om10_of(om4=np.asarray(om)), dv)})
    return tot


def killing_taylor(kind, **kw):
    """Taylor data of the Killing data at x = 0 for P_b, Delta, M_Om, K_b"""
    T = {}
    if kind == 'P':
        T[Z4] = (kw['b'], np.zeros((4, 4)), 0.0)
    elif kind == 'Delta':
        T[Z4] = (np.zeros(4), np.zeros((4, 4)), 8.0)
        for mu in range(4):
            e = [0, 0, 0, 0]; e[mu] = 1
            T[tuple(e)] = (2 * np.eye(4)[mu], np.zeros((4, 4)), 0.0)
    elif kind == 'M':
        Om = np.asarray(kw['Om'], dtype=float)
        T[Z4] = (np.zeros(4), Om.T, 0.0)
        for n in range(4):
            e = [0, 0, 0, 0]; e[n] = 1
            T[tuple(e)] = (Om[:, n], np.zeros((4, 4)), 0.0)
    elif kind == 'K':
        b = np.asarray(kw['b'], dtype=float)
        for rho in range(4):
            e = [0, 0, 0, 0]; e[rho] = 1
            om = np.zeros((4, 4))
            for m in range(4):
                for n in range(4):
                    om[m, n] = 2 * ((rho == m) * b[n] - (rho == n) * b[m])
            T[tuple(e)] = (np.zeros(4), om, -8 * b[rho])
        for rho in range(4):
            for sig in range(rho, 4):
                e = [0, 0, 0, 0]; e[rho] += 1; e[sig] += 1
                if rho == sig:
                    a = b.copy(); a[rho] -= 2 * b[rho]
                else:
                    a = np.zeros(4); a[sig] -= 2 * b[rho]; a[rho] -= 2 * b[sig]
                T[tuple(e)] = (a, np.zeros((4, 4)), 0.0)
    return T


def R_op(R6):
    return W.const(even_local(np.zeros(4), om10_of(R6=np.asarray(R6, dtype=complex)), 0.0))


# ------------------------------------------------------------------------------------------------ operators from blocks
def block_poly(blk):
    """the operator read off a two-leg block (qa_e0.block_operator) as a matrix polynomial in p (degree 1)"""
    return from_fun(lambda p: E0.block_operator(blk, p), 1)


def field_rows():
    return [i for i in range(NS) if PARV[i] == E.PAR['A'] or True]


FIELD_IDX = np.r_[rng('c'), rng('A'), rng('l')] if False else np.concatenate([np.arange(O[t], O[t] + E.SZ[t]) for t in ('c', 'A', 'l')])
AFIELD_IDX = np.concatenate([np.arange(O[t], O[t] + E.SZ[t]) for t in ('cs', 'As', 'ls')])


def restrict(Pp, rows, cols):
    out = {}
    for k, v in Pp.items():
        M = np.zeros_like(v)
        M[np.ix_(rows, cols)] = v[np.ix_(rows, cols)]
        if np.abs(M).max() > TOL:
            out[k] = M
    return out


def xi_op(xi):
    """xi. from the S^(1)(xi) block, normalised to the formula field arrows (uniform factor c)"""
    gen = S1.quad_block(S1.odd_terms(np.asarray(xi, complex), ('T1', 'T2', 'T3', 'T4')))
    p = np.array([1, -2, 3, 1], dtype=complex)
    Xb = E0.block_operator(gen, p); Xf = E0.op_xi_fields(xi, p)
    fld = FIELD_IDX
    sb = Xb[np.ix_(fld, fld)]; sf = Xf[np.ix_(fld, fld)]
    nz = np.abs(sf) > 1e-9
    rr = np.unique(np.round(sb[nz] / sf[nz], 9))
    assert len(rr) == 1, rr
    c = complex(rr[0])
    P = block_poly(gen)
    return W.const(pscale(P, 1 / c), par=1), c, bool(np.allclose(sb[~nz], 0))


def s0_op(eta, c):
    gen = S1.quad_block(S1.s0_term(np.asarray(eta, complex)))
    return W.const(pscale(block_poly(gen), 1 / c), par=1)


def eta_op(eta, c=None):
    eta = np.asarray(eta, complex)
    tot = W(par=1)
    corr = W(par=1)
    for mu in range(4):
        xm, cc, _ = xi_op(S1.SS[mu] @ eta)
        c = cc if c is None else c
        e = [0, 0, 0, 0]; e[mu] = 1
        tot = tot + X_mono(e) * xm
        P = xm.t[Z4]
        Pa = restrict(P, AFIELD_IDX, list(range(NS)))
        corr = corr + W.const(pD(Pa, mu), par=1)
    Y = s0_op(eta, c)
    return tot + corr + Y, corr, Y


def scalar_func_checks():
    """the scalar-function identities used by Lemma lem:op-comm (i), Lemma lem:op-lines (ii) along Delta, with
    g(H) = int_eps^T e^{-tH} dt, E(H) = e^{-eps H} - e^{-T H}"""
    H, e, T, t = sp.symbols('H epsilon T t', positive=True)
    g = sp.integrate(sp.exp(-t * H), (t, e, T))
    Ef = sp.exp(-e * H) - sp.exp(-T * H)
    out = {}
    out['H g(H) = E(H)'] = sp.simplify(H * g - Ef) == 0
    # [v., g(H)] = -4 H g'(H) when [v., H] = -4 H;  [v., Q^GF g] = -4 Q^GF g - 4 Q^GF H g' = -4 (eps d_eps + T d_T) (Q^GF g)
    lhs = -4 * g - 4 * H * sp.diff(g, H)
    rhs = -4 * (e * sp.diff(g, e) + T * sp.diff(g, T))
    out['Var_Delta = -4 (eps d_eps + T d_T) P'] = sp.simplify(lhs - rhs) == 0
    # composite line along Delta: E [v.,P*] - P* [v.,E] = 0 with [v.,f(H)] = -4 H f'(H)
    vP = -4 * g - 4 * H * sp.diff(g, H)               # Q^GF factored out
    vE = -4 * H * sp.diff(Ef, H)
    out['[Q, P* Delta. P*] = E[v.,P*] - P*[v.,E] = 0'] = sp.simplify(Ef * vP - g * vE) == 0
    return out


def run(log=print):
    res = {}
    gates = []
    Qm, Qg, Hm = Qop(), QGFop(), Hop()
    res['Q^2 = 0'] = (Qm * Qm).iszero()
    res['[Q,Q^GF] = H'] = (Qm.comm(Qg) - Hm).iszero()
    gates.append(('OP0: Q^2 = 0, [Q,Q^GF] = H', res['Q^2 = 0'] and res['[Q,Q^GF] = H']))
    b = np.array([1, -2, 1, 3], dtype=float)
    Om = np.array([[0, 1, -2, 1], [-1, 0, 1, 2], [2, -1, 0, -1], [-1, -2, 1, 0]], dtype=float)
    R6 = np.array([[0, 1, -1, 2, 0, 1], [-1, 0, 2, 0, 1, -1], [1, -2, 0, 1, -1, 0],
                   [-2, 0, -1, 0, 2, 1], [0, -1, 1, -2, 0, 1], [-1, 1, 0, -1, -1, 0]], dtype=float)
    ops = {'P_b': even_from_killing(killing_taylor('P', b=b)),
           'Delta': even_from_killing(killing_taylor('Delta')),
           'M_Om': even_from_killing(killing_taylor('M', Om=Om)),
           'R': R_op(R6),
           'K_b': even_from_killing(killing_taylor('K', b=b))}
    # pairing preservation (formula operators): X^T Kn + Kn X = 0 for the constant-coefficient parts with p -> -p on the
    # transposed side is implied by [x.,Q] = 0 checks below; checked directly at x-degree 0 for P, R, M spin, Delta weights
    for name, X in ops.items():
        cq = X.comm(Qm)
        res['[%s.,Q] = 0' % name] = cq.iszero()
        cg = X.comm(Qg)
        ch = X.comm(Hm)
        res['[%s.,Q^GF]' % name] = 'zero' if cg.iszero() else 'nonzero (x-degree %d)' % cg.xdeg()
        res['[%s.,H]' % name] = 'zero' if ch.iszero() else 'nonzero (x-degree %d)' % ch.xdeg()
        gates.append(('OP0: [%s., Q] = 0' % name, cq.iszero()))
    for name in ('P_b', 'M_Om', 'R'):
        ok = ops[name].comm(Qg).iszero() and ops[name].comm(Hm).iszero()
        gates.append(('OP0 Lemma op-comm (ii): [%s.,Q^GF] = [%s.,H] = 0 (Var = 0)' % (name, name), ok))
    okD = (ops['Delta'].comm(Qg) + Qg.scale(4)).iszero() and (ops['Delta'].comm(Hm) + Hm.scale(4)).iszero()
    gates.append(('OP0 Lemma op-comm (i): [Delta.,Q^GF] = -4 Q^GF, [Delta.,H] = -4 H', okD))
    # K_b: [v.,Q^GF] = 4 (b,x) Q^GF + C_K;  [v.,H] = 4 (b,x) H - 4 (w-1)(b,d) + 4 b_nu Sigma^{rho nu} d_rho
    bx = W({tuple(np.eye(4, dtype=int)[m]): {Z4: b[m] * np.eye(NS, dtype=complex)} for m in range(4)})
    CK = ops['K_b'].comm(Qg) - (bx * Qg).scale(4)
    res['C_K := [K_b.,Q^GF] - 4(b,x)Q^GF: x-degree'] = CK.xdeg()
    res['C_K p-degree'] = max((sum(k) for v in CK.t.values() for k in v), default=-1)
    comps = set()
    for v in CK.t.values():
        for M in v.values():
            for t1 in SLOTS:
                for t2 in SLOTS:
                    if np.abs(M[rng(t1), rng(t2)]).max() > TOL:
                        comps.add('%s<-%s' % (t1, t2))
    res['C_K components'] = sorted(comps)
    gates.append(('OP0 Lemma op-comm (v): C_K = [K_b.,Q^GF] - 4(b,x)Q^GF is position independent', CK.xdeg() <= 0))
    # [v.,H] formula
    pred = (bx * Hm).scale(4)
    lin = {}
    corr = np.zeros((NS, NS), complex)
    for mu in range(4):
        Mmu = np.zeros((NS, NS), complex)
        for t in SLOTS:
            s = rng(t)
            Mmu[s, s] += -4 * (WEYL_SLOT[t] - 1) * b[mu] * np.eye(E.SZ[t]) * 1j          # -4 (w-1) b_mu d_mu
        # + 4 b_nu Sigma^{rho nu} d_rho : vector rep on A, A* ((Sigma^{rho nu} A)_m = d_{m rho} A_nu - d_{m nu} A_rho),
        # spinor rep on lam, dual on lam*
        om_rho = np.zeros((4, 4))
        for nu in range(4):
            # Sigma^{mu nu} b_nu as the om matrix of the element sum_nu b_nu Sigma^{mu nu}: om_{m n} = d_{m mu} b_n - d_{n mu} b_m
            pass
        V = np.zeros((10, 10), complex)
        for nu in range(4):
            V[mu, nu] += b[nu]; V[nu, mu] -= b[nu]
        Mmu[rng('A'), rng('A')] += 4 * 1j * V
        Mmu[rng('As'), rng('As')] += 4 * 1j * V
        Sl = np.zeros((16, 16), complex)
        for nu in range(4):
            if nu != mu:
                Sg, _ = S1.spin(mu, nu)
                Sl += b[nu] * Sg
        Mmu[rng('l'), rng('l')] += 4 * 1j * Sl
        Mmu[rng('ls'), rng('ls')] += 4 * 1j * (-Sl.T)
        e = [0, 0, 0, 0]; e[mu] = 1
        lin[tuple(e)] = Mmu
    pred = pred + W({Z4: lin})
    diffH = ops['K_b'].comm(Hm) - pred
    res['[K_b.,H] - formula (max abs)'] = diffH.maxabs()
    gates.append(('OP0 Lemma op-comm (v): [K_b.,H] = 4(b,x)H - 4(w-1)(b,d) + 4 b_nu Sigma^{rho nu} d_rho', diffH.iszero()))
    # odd generators
    xiP = C.S1.chir_basis('lamP'); xiP = sum(int(c) * v for c, v in zip([1, 2, -1, 1, 0, 1, -2, 1], xiP)).astype(complex)
    xiM = C.S1.chir_basis('lamM'); xiM = sum(int(c) * v for c, v in zip([1, 2, -1, 1, 0, 1, -2, 1], xiM)).astype(complex)
    for nm, xi in (('xi(S+W)', xiP), ('xibar(S-W*)', xiM)):
        X, c, zz = xi_op(xi)
        res['%s block/formula field-arrow factor' % nm] = str(c)
        ok = X.comm(Qm).iszero()
        gates.append(('OP0: [%s., Q] = 0' % nm, ok))
        gates.append(('OP0 Lemma op-comm (iii): [%s., H] = 0' % nm, X.comm(Hm).iszero()))
        Cx = X.comm(Qg)
        comps = set()
        for v in Cx.t.values():
            for M in v.values():
                for t1 in SLOTS:
                    for t2 in SLOTS:
                        if np.abs(M[rng(t1), rng(t2)]).max() > TOL:
                            comps.add('%s<-%s' % (t1, t2))
        res['C_%s components' % nm] = sorted(comps)
        pdeg = {sum(k) for v in Cx.t.values() for k in v}
        res['C_%s p-degrees' % nm] = sorted(pdeg)
        gates.append(('OP0 Lemma op-comm (iii): C_%s even, order one, components c<-l, l<-As, A<-ls, ls<-cs' % nm,
                      pdeg == {1} and comps == {'c<-l', 'l<-As', 'A<-ls', 'ls<-cs'}))
    etaP = sum(int(c) * v for c, v in zip([2, -1, 1, 0, 1, 1, -1, 2], C.S1.chir_basis('lamsP'))).astype(complex)
    etaM = sum(int(c) * v for c, v in zip([2, -1, 1, 0, 1, 1, -1, 2], C.S1.chir_basis('lamsM'))).astype(complex)
    for nm, eta in (('eta(S+W*)', etaP), ('etabar(S-W)', etaM)):
        X, corr, Y = eta_op(eta)
        ok = X.comm(Qm).iszero()
        gates.append(('OP0: [%s., Q] = 0 (eta. = x^mu xi_mu. + eta^0 + Y_eta)' % nm, ok))
        okwo = (X - corr).comm(Qm).iszero()
        res['%s: [x^mu xi_mu. + Y_eta, Q] = 0 without eta^0' % nm] = okwo
        # [eta., H] = 2 sum_mu xi_mu. d_mu
        pred = W(par=1)
        for mu in range(4):
            xm, _, _ = xi_op(S1.SS[mu] @ eta)
            e = [0, 0, 0, 0]; e[mu] = 1
            pred = pred + xm * W.const({tuple(e): 1j * np.eye(NS, dtype=complex)})
        dd = X.comm(Hm) - pred.scale(2)
        gates.append(('OP0 Lemma op-comm (iv): [%s., H] = 2 sum_mu xi_mu. d_mu' % nm, dd.iszero()))
        res['%s: Y_eta components' % nm] = sorted({'%s<-%s' % (t1, t2) for v in Y.t.values() for M in v.values()
                                                  for t1 in SLOTS for t2 in SLOTS if np.abs(M[rng(t1), rng(t2)]).max() > TOL})
    # blocks used in the tables vs formula (field rows, constant-coefficient Taylor terms)
    import op_kern as K
    def blk_vs_formula(gen, a, om4, dv, R6=None):
        P = block_poly(gen.quad)
        F = even_local(np.asarray(a, dtype=complex), om10_of(om4=om4, R6=R6), dv)
        Pf = restrict(P, FIELD_IDX, FIELD_IDX); Ff = restrict(F, FIELD_IDX, FIELD_IDX)
        # uniform factor
        ratios = set()
        for k in set(Pf) | set(Ff):
            A_ = Pf.get(k); B_ = Ff.get(k)
            if A_ is None or B_ is None:
                return None
            nz = np.abs(B_) > TOL
            if not np.allclose(A_[~nz], 0):
                return None
            ratios |= set(np.round(A_[nz] / B_[nz], 9).tolist())
        return ratios
    checks = {}
    checks['P_b'] = blk_vs_formula(K.even('P', a=b), b, None, 0.0)
    checks['Delta weights (dv=8)'] = blk_vs_formula(K.even('D0', dv=8.0), np.zeros(4), None, 8.0)
    checks['Delta transport (a=2e_0)'] = blk_vs_formula(K.even('Ds0', a=2 * np.eye(4)[0]), 2 * np.eye(4)[0], None, 0.0)
    checks['M spin (om = Om^T)'] = blk_vs_formula(K.even('Mspin', om=Om.T), np.zeros(4), Om.T, 0.0)
    checks['R'] = blk_vs_formula(K.even('R', Wperp=R6), np.zeros(4), None, 0.0, R6=R6)
    om1 = killing_taylor('K', b=b)[(1, 0, 0, 0)]
    checks['K linear (rho=0)'] = blk_vs_formula(K.even('K1_0', om=om1[1], dv=om1[2]), np.zeros(4), om1[1], om1[2])
    res['S^(1) blocks / formula operator on field rows (uniform factor)'] = {k: (sorted(str(complex(x)) for x in v) if v is not None else 'MISMATCH') for k, v in checks.items()}
    uni = [v for v in checks.values()]
    okb = all(v is not None and len(v) == 1 for v in uni) and len({next(iter(v)) for v in uni}) == 1
    gates.append(('OP0: the S^(1)(x) blocks of the tables = formula operators x. on the field rows (one uniform factor for every even generator)', okb))
    sf = scalar_func_checks()
    res.update(sf)
    gates.append(('OP0 Lemma op-comm (i) / op-lines (ii): Var_Delta = -4(eps d_eps + T d_T)P, Delta-line Q-closed, Q P* + P* Q = E', all(sf.values())))
    # lines: [Q, P* x. P*] = E x. P* - P* x. E for even x; zero for P_b, M_Om, R (x. commutes with Q^GF and H)
    res['lines'] = 'P_b, M_Om, R: [x.,Q^GF] = [x.,H] = 0 => x. commutes with P*, E => [Q,P* x. P*] = 0; Delta: scalar identity above; K_b: [v.,P*]E - [v.,E]P* != 0 since C_K != 0'
    log(res)
    return res, gates
