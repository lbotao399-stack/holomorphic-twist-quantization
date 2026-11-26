"""HK2 engine A: K_b on two legs (second-order momentum injection) and the log T coefficient of the floating
local vertex s_{K_b} Psi = 4 int (cbar, iota_b A|_V).
S^(1)_Psi(K_b) at the vertex point y: v(y) = (y,y) b - 2(b,y) y = sum_{r<=s} y^r y^s a^(rs) + 0, the linear Taylor data
(om^(r), dv^(r) = -8 b_r) of d v, and the position-independent s_{K_b}Psi; every Taylor block carries the cbar term
-(v.cbar, cbar^*) of its own data (hk2.even_terms56).  Canonical density (last leg eliminated), value
alpha delta + beta^mu d_mu delta + gamma^{mu nu} d_mu d_nu delta:
  y^r term (graph G_r(r_vec)):        alpha += -i d_r G_r(0),            beta^r += -i G_r(0)
  y^r y^s term (graph G_rs(r_vec)):    alpha += -d_r d_s G_rs(0), beta^s += -d_r G_rs(0), beta^r += -d_s G_rs(0),
                                       gamma^{rs} += -G_rs(0)   (r = s: alpha += -d_r^2 G, beta^r += -2 d_r G, gamma^{rr} += -G)
with r_vec injected at the S block and absorbed by the last leg; d_r G by the exact t^1 coefficient, d_r d_s G by exact
Lagrange interpolation of the t^1 coefficient along e_s."""
import itertools, time
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
import hk2fit as HF
import hk2_tasks as T1
SA, SO, SF = H.SA, H.SO, H.SF
V0 = SA.vzero
I4 = np.eye(4, dtype=int)
MI = (Fraction(0), Fraction(-1))
M1 = (Fraction(-1), Fraction(0))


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


def _legs_shift(L, r0=None, r1=None):
    L2 = [dict(l) for l in L]
    last = dict(L2[-1])
    if r0 is not None:
        last['p0'] = last['p0'] - np.asarray(r0, dtype=complex)
    if r1 is not None:
        last['p1'] = last['p1'] - np.asarray(r1, dtype=int)
    L2[-1] = last
    return L2


def _cyc(L, gen, r0=None, r1=None, w='fin'):
    res = SA.cycle_sum(L, [gen], slotnames=['K'], r0=None if r0 is None else np.asarray(r0, dtype=complex), r1=r1, what=(w,))
    return SO.reduce_colour(res, 2, w, 0).get('(Y0,Y1)', V0()), SO.reduce_colour(res, 2, w, 1).get('(Y0,Y1)', V0())


def _lagrange_d(h):
    pts = list(range(-h, h + 1))
    w = {}
    for j in pts:
        num = [Fraction(1)]; den = Fraction(1)
        for i in pts:
            if i == j:
                continue
            num = [Fraction(0)] + num
            for k in range(len(num) - 1):
                num[k] = num[k] - i * num[k + 1]
            den *= (j - i)
        w[j] = num[1] / den
    return w


_GK = {}


def gens_K(b):
    key = tuple(np.asarray(b).tolist())
    if key not in _GK:
        lin, quad = K_taylor(b)
        g = {'lin': {r: SA.gen_even('Klin%d' % r, om=om, dv=dv) for r, (om, dv) in lin.items()},
             'quad': {rs: SA.gen_even('Kq%d%d' % rs, a=c) for rs, c in quad.items()}}
        if H.STATE['mode'] == 'new':
            g['sK'] = SA.Gen('sK', H.S1.quad_block(H.sK_term(b)), None, 0)
        _GK[key] = g
    return _GK[key]


def K_density(L, b, w='fin', dmax=6):
    """canonical density (alpha, beta[mu], gamma[mu][nu]) of the two-leg defect-cycle sum along K_b"""
    g = gens_K(b)
    alpha = V0(); beta = [V0() for _ in range(4)]; gamma = [[V0() for _ in range(4)] for _ in range(4)]
    if 'sK' in g:
        a0, _ = _cyc(L, g['sK'], w=w)
        alpha = SA.vadd(alpha, a0)
    for r, gen in g['lin'].items():
        G0, G1 = _cyc(_legs_shift(L, r1=I4[r]), gen, r1=I4[r], w=w)
        alpha = SA.vadd(alpha, SA.vscale(G1, MI))
        beta[r] = SA.vadd(beta[r], SA.vscale(G0, MI))
    W = _lagrange_d((dmax + 2) // 2)
    for (r, s), gen in g['quad'].items():
        Gr0, Gr1 = _cyc(_legs_shift(L, r1=I4[r]), gen, r1=I4[r], w=w)              # G(0), d_r G(0)
        Gs1 = Gr1 if r == s else _cyc(_legs_shift(L, r1=I4[s]), gen, r1=I4[s], w=w)[1]
        drs = V0()                                                                 # d_s d_r G(0)
        for j, cj in W.items():
            if cj == 0:
                continue
            rj = (j * I4[s]).astype(complex)
            _, t1 = _cyc(_legs_shift(L, r0=rj, r1=I4[r]), gen, r0=rj, r1=I4[r], w=w)
            drs = SA.vadd(drs, SA.vscale(t1, (cj, Fraction(0))))
        alpha = SA.vadd(alpha, SA.vscale(drs, M1))
        if r == s:
            beta[r] = SA.vadd(beta[r], SA.vscale(Gr1, (Fraction(-2), Fraction(0))))
            gamma[r][r] = SA.vadd(gamma[r][r], SA.vscale(Gr0, M1))
        else:
            beta[s] = SA.vadd(beta[s], SA.vscale(Gr1, M1))
            beta[r] = SA.vadd(beta[r], SA.vscale(Gs1, M1))
            gamma[r][s] = SA.vadd(gamma[r][s], SA.vscale(Gr0, M1))
    return alpha, beta, gamma


def _kb_basis(b):
    """weight-3 two-leg structures linear in b (values on legs: first leg p, second -p; d -> i p)"""
    b4 = np.asarray(b, dtype=complex)
    SBm = [np.asarray(m) for m in SF.SB]
    def V(x):
        return np.asarray(x)[:4]
    def eps4(a, c, d, e):
        return complex(np.linalg.det(np.array([a, c, d, e], dtype=complex)))
    out = {
        ('AV', 'AV'): [('i(b.a1)(p.a2)', lambda L: 1j * (b4 @ V(L[0]['pol'])) * (L[0]['p0'] @ V(L[1]['pol']))),
                       ('i(p.a1)(b.a2)', lambda L: 1j * (L[0]['p0'] @ V(L[0]['pol'])) * (b4 @ V(L[1]['pol']))),
                       ('i(b.p)(a1.a2)', lambda L: 1j * (b4 @ L[0]['p0']) * (V(L[0]['pol']) @ V(L[1]['pol']))),
                       ('eps(b,p,a1,a2)', lambda L: eps4(b4, L[0]['p0'], V(L[0]['pol']), V(L[1]['pol'])))],
        ('AW', 'AW'): [('i(b.p)(a1.a2)_perp', lambda L: 1j * (b4 @ L[0]['p0']) * (np.asarray(L[0]['pol'])[4:] @ np.asarray(L[1]['pol'])[4:]))],
        ('lamP', 'lamM'): [('u^T rho(b) w', lambda L: np.asarray(L[0]['pol']) @ (sum(b4[m] * SBm[m] for m in range(4)) @ np.asarray(L[1]['pol'])))],
        ('c', 'AsV'): [('c (b.alpha)', lambda L: L[0]['pol'][0] * (b4 @ V(L[1]['pol'])))],
        ('c', 'cb'): [('i(b.p) c cbar', lambda L: 1j * (b4 @ L[0]['p0']) * L[0]['pol'][0] * L[1]['pol'][0])],
    }
    return out


def task_TA4():
    res, gates = {}, []
    b = np.array([1, -1, 2, 1])
    out = {}
    gz, bok = True, True
    for (t1, t2), basis in _kb_basis(b).items():
        R = HF.Rng(51)
        Sa, Sb = [], []
        for _ in range(len(basis) + 2):
            p = R.mom(); L = HF.legs2(t1, t2, p, R.pol(t1), R.pol(t2))
            al, be, ga = K_density(L, b)
            gz = gz and all(SA.viszero(ga[i][j]) for i in range(4) for j in range(4))
            Sa.append(([fb(L) for _, fb in basis], al))
            dD = HF.density({'kind': 'Delta'}, L)['fin'][0]
            for mu in range(4):
                Sb.append((mu, be[mu], SA.vscale(dD, (Fraction(-int(b[mu])), Fraction(0)))))
        try:
            ca, _ = HF.fit(Sa, len(basis))
            fa = dict(zip([nm for nm, _ in basis], [HF.vs(x) for x in ca]))
        except ValueError as e:
            fa = 'outside the basis: %r' % e
        ratios = set()
        for mu, bv, tv in Sb:
            if SA.viszero(tv):
                if not SA.viszero(bv):
                    ratios.add('beta nonzero where -b_mu alpha(Delta) = 0')
                continue
            ratios.add(str(SF.q2(bv[0]) / SF.q2(tv[0])) + ('' if all(SA.viszero([bv[k]]) and SA.viszero([tv[k]]) for k in range(1, 5)) else ' (+logs)'))
        out['(%s,%s)' % (t1, t2)] = {'intrinsic alpha at x_O = 0 (b-linear weight-3 structures)': fa,
                                     'beta^mu / (-b_mu alpha(Delta)) per sample': sorted(ratios)}
        bok = bok and len(ratios) <= 1
    res['Ob1(K_b)|_2 canonical density (b = (1,-1,2,1))'] = out
    gates.append(gate('G-K second position part (gamma) = 0', gz, True, gz, 'second position part = cycles along P_{d d v}: Ob1(P)|_2 = 0'))
    gates.append(gate('G-K first position part = cycles of the Killing field d_mu v', {k: v['beta^mu / (-b_mu alpha(Delta)) per sample'] for k, v in out.items()},
                      'one universal ratio', bok, 'Prop at-pos (i): d_mu v = -b_mu (2x) + rotation, Ob1(M)|_2 = 0'))
    s = sp.Symbol('s', positive=True); Tt = sp.Symbol('T', positive=True)
    tdT = sp.limit(sp.integrate(sp.pi ** 2 * s * 2 * (1 - sp.exp(-Tt * s)) * Tt * s * sp.exp(-Tt * s) / s ** 2 / (2 * sp.pi) ** 4, (s, 0, sp.oo)), Tt, sp.oo)
    coef = sp.nsimplify(tdT * 2 * 1 * 4)
    res['log T along K_b'] = {'T d_T int d^4p/(2pi)^4 ((1 - e^{-T p^2})/p^2)^2': str(sp.simplify(tdT)),
                              'fibre factors': 'A(x)A: 2 (-,-)^{-1}; cbar(x)c: +1 (-,-)^{-1}; vertex s_{K_b}Psi = 4 int (cbar, iota_b A|_V)',
                              'coefficient of log T x (cut tree on A|_V = b (x) X_a, c = X^a)': '%s hbar = %s/(8 pi^2) hbar' % (coef, sp.nsimplify(coef * 8 * sp.pi ** 2)),
                              'inert-cbar representative (former, pullback)': '3/(8 pi^2) hbar',
                              'status': 'depends on the extension to cbar ([C]); the term is Q-closed on gauge-invariant O and drops from L(O)'}
    return res, gates


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def task_TA5():
    return {'status': 'not run in this installment'}, []
