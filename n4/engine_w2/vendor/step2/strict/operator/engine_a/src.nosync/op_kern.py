"""Engine A (route A), operator side: the two-body kernels Upsilon_x of the master formula (operator_theory.tex
Thm thm:op-master, Def def:op-defect), the composite pair kernels C_x, and the arity-zero pair kernels lc, ct_m.

A defect cycle of the pair (X_a, X_b) along x is a chain X_a - e_0 - V_1 - ... - V_n - e_n - X_b with vertices of I,
EXACTLY ONE term of S^(1)(x) (two-leg block at any gap, or the cubic term T5 with one output) and EXACTLY ONE special
line K_eps - K_0; all other lines P(eps, T = infinity).  The enumeration, the chain algebra, the exact simplex weights
  16 pi^2 [eps^0] = int_{alpha_s min} F_0 log(min_{f != s} alpha_f / alpha_s),
  16 pi^2 [eps^-m] = (1/m) int_{alpha_s min} [(min_{f != s} alpha_f)^m - alpha_s^m] F_m,
and the sign rule (Def c11-defect (ii): (-1)^{n(<sigma) + |S1(x)| (n(<s) + [s<sigma])}, (-1)^{[sigma = e_n]}, intrinsic
pair sign, global +1) are those of step2/composite_qsk/qsk/engine_a/src.nosync/qa_core.py (imported read-only).

Generators (Def def:op-gens), vertex S^(1)(x) built by qa_s1 (even: int((v.A,A*) - (v.lam,lam*) - (v.c,c*)),
v. = a.d + 1/2 om Sigma + (w/4) div v at the vertex; odd: T1..T5; eta: s0 + sum_mu x^mu S^(1)(rho(e_mu) eta)).
Position monomials of the Killing data centred at the point x_O of the density: z^mu -> -i d/dr_mu (exact, as the
t^1 coefficient of the block momentum r = t e_mu: cq_gcore), z^mu z^nu -> -d/dr_nu [t^1 coefficient at r = j e_nu]
(exact Lagrange interpolation in j).  Keys:
  ('P', b)        P_b:  a = b
  ('D0',)         Upsilon^0_Delta: dv = 8 at the vertex; a = 2 z
  ('M0', Om)      Upsilon^0_{M_Om}, v = Om x: om = Om^T (Lie derivative convention), a = Om z
  ('R', Rm)       R in so(W_R^perp): Wperp = Rm (6x6 antisymmetric) on A|_perp and its spin lift on lambda
  ('xi', xi)      xi in Sigma (16-vector): T1..T5
  ('eta0', eta)   Upsilon^0_eta, eta in Sigma^*: s0 + sum_mu (-i d/dr_mu) [S^(1)(rho(e_mu) eta)]
  ('etapos', eta, mu)  S^(1)(rho(e_mu) eta) at r = 0 (the coefficient of x_O^mu)
  ('K0', b)       Upsilon^0_{K_b}: v(z) = z^2 b - 2 (b.z) z (linear part: om^(rho), dv^(rho); quadratic: a^(rho sigma))
  ('Kfull', b, xO)  K_b at x_O from the Taylor data of v(x) at x_O directly (for G-pos)
  ('Dfull', xO), ('Mfull', Om, xO): the same for Delta and M (structural linearity check)."""
from fractions import Fraction
import numpy as np
import op_common as C

QC, S1 = C.QC, C.S1
vzero, vadd, vscale = C.vzero, C.vadd, C.vscale

_GEN_CACHE = {}


def _key_of(obj):
    if isinstance(obj, np.ndarray):
        return tuple(np.round(obj, 12).ravel().tolist())
    if isinstance(obj, (list, tuple)):
        return tuple(_key_of(o) for o in obj)
    return obj


def even(name, a=None, om=None, dv=0.0, Wperp=None):
    key = ('even', _key_of(a), _key_of(om), dv, _key_of(Wperp))
    if key not in _GEN_CACHE:
        kw = {}
        if a is not None:
            kw['a'] = np.asarray(a, dtype=complex)
        if om is not None:
            kw['om'] = np.asarray(om, dtype=complex)
        if dv:
            kw['dv'] = dv
        if Wperp is not None:
            kw['Wperp'] = np.asarray(Wperp, dtype=complex)
        _GEN_CACHE[key] = QC.even_gen(name, **kw)
    return _GEN_CACHE[key]


def odd(name, xi):
    key = ('odd', _key_of(np.asarray(xi, dtype=complex)))
    if key not in _GEN_CACHE:
        _GEN_CACHE[key] = QC.odd_gen(np.asarray(xi, dtype=complex), name=name)
    return _GEN_CACHE[key]


def s0(eta):
    key = ('s0', _key_of(np.asarray(eta, dtype=complex)))
    if key not in _GEN_CACHE:
        _GEN_CACHE[key] = QC.s0_gen(np.asarray(eta, dtype=complex))
    return _GEN_CACHE[key]


E4 = [np.eye(4, dtype=int)[m] for m in range(4)]


def K_taylor(b, xO):
    """Taylor data at x_O of the conformal Killing field v(x) = (x,x) b - 2 (b,x) x of K_b:
    returns (const (a, om, dv), linear {rho: (a, om, dv)}, quadratic {(rho<=sig): a})"""
    b = np.asarray(b, dtype=float); xO = np.asarray(xO, dtype=float)
    def v(x):
        return np.dot(x, x) * b - 2 * np.dot(b, x) * x
    def jac(x):                                   # d_m v_n
        J = np.zeros((4, 4))
        for m in range(4):
            for n in range(4):
                J[m, n] = 2 * x[m] * b[n] - 2 * b[m] * x[n] - 2 * np.dot(b, x) * (m == n)
        return J
    def om_of(x):
        J = jac(x)
        return 0.5 * (J - J.T)
    def dv_of(x):
        return float(np.trace(jac(x)))
    const = (v(xO), om_of(xO), dv_of(xO))
    lin = {}
    for rho in range(4):
        e = np.eye(4)[rho]
        # linear Taylor coefficient: v(xO + s e) = v(xO) + s (d_rho v) + s^2 (...); exact for quadratic v
        a1 = (v(xO + e) - v(xO - e)) / 2
        om1 = om_of(xO + e) - om_of(xO)              # om is affine in x
        dv1 = dv_of(xO + e) - dv_of(xO)
        lin[rho] = (a1, om1, dv1)
    quad = {}
    for rho in range(4):
        for sig in range(rho, 4):
            if rho == sig:
                e = np.eye(4)[rho]
                a2 = (v(xO + e) + v(xO - e) - 2 * v(xO)) / 2
            else:
                e, f = np.eye(4)[rho], np.eye(4)[sig]
                a2 = (v(xO + e + f) - v(xO + e) - v(xO + f) + v(xO))
            if np.any(np.abs(a2) > 1e-12):
                quad[(rho, sig)] = a2
    return const, lin, quad


def terms(gk):
    """list of terms (kind, Gen, data, coefficient): kind 'plain' (r = 0), 'd1' (d/dr_mu), 'd2' (d^2/dr_rho dr_sig)"""
    k = gk[0]
    T = []
    if k == 'P':
        T.append(('plain', even('P', a=np.asarray(gk[1])), None, C.ONE))
    elif k == 'D0':
        T.append(('plain', even('D0', dv=8.0), None, C.ONE))
        for mu in range(4):
            T.append(('d1', even('Ds%d' % mu, a=2 * E4[mu]), mu, C.MI))
    elif k == 'Dfull':
        xO = np.asarray(gk[1])
        T.append(('plain', even('Dc', a=2 * xO, dv=8.0), None, C.ONE))
        for mu in range(4):
            T.append(('d1', even('Ds%d' % mu, a=2 * E4[mu]), mu, C.MI))
    elif k == 'M0':
        Om = np.asarray(gk[1], dtype=float)
        T.append(('plain', even('Mspin', om=Om.T), None, C.ONE))
        for n in range(4):
            if np.any(Om[:, n]):
                T.append(('d1', even('Mtr%d' % n, a=Om[:, n]), n, C.MI))
    elif k == 'Mfull':
        Om = np.asarray(gk[1], dtype=float); xO = np.asarray(gk[2])
        T.append(('plain', even('Mc', a=Om @ xO, om=Om.T), None, C.ONE))
        for n in range(4):
            if np.any(Om[:, n]):
                T.append(('d1', even('Mtr%d' % n, a=Om[:, n]), n, C.MI))
    elif k == 'R':
        T.append(('plain', even('R', Wperp=np.asarray(gk[1], dtype=float)), None, C.ONE))
    elif k == 'xi':
        T.append(('plain', odd('xi', gk[1]), None, C.ONE))
    elif k == 'eta0':
        eta = np.asarray(gk[1], dtype=complex)
        T.append(('plain', s0(eta), None, C.ONE))
        for mu in range(4):
            T.append(('d1', odd('xi_mu%d' % mu, S1.SS[mu] @ eta), mu, C.MI))
    elif k == 'etapos':
        eta = np.asarray(gk[1], dtype=complex); mu = gk[2]
        T.append(('plain', odd('xi_mu%d' % mu, S1.SS[mu] @ eta), None, C.ONE))
    elif k == 'K0':
        b = np.asarray(gk[1], dtype=float)
        const, lin, quad = K_taylor(b, np.zeros(4))
        for rho in range(4):
            a1, om1, dv1 = lin[rho]
            if np.any(a1):
                pass                                      # the linear part of v(z) has no transport term at x_O = 0
            T.append(('d1', even('K1_%d' % rho, a=a1 if np.any(a1) else None, om=om1, dv=dv1), rho, C.MI))
        for (rho, sig), a2 in quad.items():
            T.append(('d2', even('K2_%d%d' % (rho, sig), a=a2), (rho, sig), C.M1))
    elif k == 'Kfull':
        b = np.asarray(gk[1], dtype=float); xO = np.asarray(gk[2], dtype=float)
        const, lin, quad = K_taylor(b, xO)
        a0, om0, dv0 = const
        T.append(('plain', even('Kc', a=a0, om=om0, dv=dv0), None, C.ONE))
        for rho in range(4):
            a1, om1, dv1 = lin[rho]
            T.append(('d1', even('Kl_%d' % rho, a=a1, om=om1, dv=dv1), rho, C.MI))
        for (rho, sig), a2 in quad.items():
            T.append(('d2', even('K2_%d%d' % (rho, sig), a=a2), (rho, sig), C.M1))
    else:
        raise ValueError(gk)
    return T


def _lagrange_d1(h):
    """weights c_j (j = -h..h) with f'(0) = sum c_j f(j) exactly for polynomials of degree <= 2h"""
    pts = list(range(-h, h + 1))
    w = {}
    for j in pts:
        num = [Fraction(1)]
        den = Fraction(1)
        for i in pts:
            if i == j:
                continue
            num = [Fraction(0)] + num
            for kk in range(len(num) - 1):
                num[kk] = num[kk] - i * num[kk + 1]
            den *= (j - i)
        w[j] = num[1] / den
    return w


def _acc(tot, parts, v, p, c):
    for w_, x in v.items():
        tot[w_] = vadd(tot[w_], vscale(x, c))
    if parts is not None and p is not None:
        for key, x in p.items():
            kk = (key[0], key[2], key[3])           # (what, S2/S3, adjacency)
            parts[kk] = vadd(parts.get(kk, vzero()), vscale(x, c))


def ups(gk, Xa, Xb, legs, what=('fin',), split=False, dmax=None):
    """Upsilon_x without the finite special vertices: [eps^0] (and poles) of the defect cycles of the pair, summed over
    every placement; split=True also returns {(what, S2|S3, line|special): value}"""
    tot = {w_: vzero() for w_ in what}
    parts = {} if split else None
    for kind, gen, data, coef in terms(gk):
        if kind == 'plain':
            r = QC.pair_value(Xa, Xb, legs, gen, what=what, split=split)
            v, p = (r if split else (r, None))
            _acc(tot, parts, v, p, coef)
        elif kind == 'd1':
            r1 = E4[data]
            r = QC.pair_value(Xa, Xb, legs, gen, what=what, r1=r1, tord=1, split=split)
            v, p = (r if split else (r, None))
            _acc(tot, parts, v, p, coef)
        elif kind == 'd2':
            rho, sig = data
            h = ((dmax if dmax is not None else 6) + 2) // 2
            W = _lagrange_d1(h)
            for j, cj in W.items():
                if cj == 0:
                    continue
                r0 = (j * E4[sig]).astype(complex)
                r = QC.pair_value(Xa, Xb, legs, gen, what=what, r0=r0, r1=E4[rho], tord=1, split=split)
                v, p = (r if split else (r, None))
                _acc(tot, parts, v, p, (coef[0] * cj, coef[1] * cj))
    if split:
        return tot, parts
    return tot


def composite(gk, Xa, Xb, legs, what=('fin',)):
    """C_x: the defect cycles with the vertex on a line (special line not adjacent to the S block), i.e. the
    special-edge composite cycles of Def c11-sp; for even x acting on A|_V"""
    tot, parts = ups(gk, Xa, Xb, legs, what=what, split=True)
    out = {w_: vzero() for w_ in what}
    for (w_, st, adj), v in parts.items():
        if adj == 'line':
            out[w_] = vadd(out[w_], v)
    return out, tot, parts


def lc(Xa, Xb, legs):
    """arity-zero pair kernel: coefficient of log eps of the plain cycles through the pair (two-letter kernel), units
    hbar/16pi^2, intrinsic sign as ea_kern.kernel (cq_gval.logkernel, Gaussian momenta)"""
    return C.GV.logkernel(Xa, Xb, legs, 'log')


def ct(Xa, Xb, legs, m):
    return C.GV.logkernel(Xa, Xb, legs, ('eps', m))


def arity0(Xa, Xb, legs, what=('fin',)):
    """special-edge cycles of the pair with vertices of I only (no S block): [eps^0] and poles (Upsilon_0 without the
    finite special vertex)"""
    return QC.pair_value(Xa, Xb, legs, QC.zero_gen(), what=what)


def plain1(gk, Xa, Xb, legs, m):
    """arity-one counterterm cycles of the pair along x (one S block on the cycle, no special line): log eps and
    eps^-m coefficients; position monomials as in ups()"""
    out = {'log': vzero(), m: vzero()}
    for kind, gen, data, coef in terms(gk):
        if kind == 'plain':
            r = QC.plain_value(Xa, Xb, legs, gen, m)
        elif kind == 'd1':
            raise NotImplementedError('plain1 with position monomials')
        else:
            raise NotImplementedError
        for k2 in out:
            out[k2] = vadd(out[k2], vscale(r[k2], coef))
    return out
