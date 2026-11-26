"""Lane W2 session 2, item (c): Q_1 and S_1 on the su(1|1) family in frame Psi, and {Q,S} = D + M + R at order hbar on cyclic states.

Letters (cq_su11): Z = iota_{zZ} A_perp (zZ = e_4 + i e_5), psi = lam_PSI (lambda_+ weight vector); on-shell legs (null q, Weyl u(q)).
Supercharges: xi in S_+ (x) W with rho(zZ) xi = q_xi PSI (Lambda_0(xi) Z = q_xi psi, n_xi = 1), eta in S_+ (x) W^* with
(PSI, rho(e_J) eta) = s_eta zZ_J (Lambda_0(eta) psi = n_eta s_eta Z, n_eta = -1): weight vectors, so both act inside the sector
(charge conservation; no other two-letter word of the same charges and weight).
Two-site densities (adjacent ordered pair, planar factor 1/2, normalised by the letter-on-leg values of the output word):
   h_x[(X,Y)][(Y1,Y2)] = Upsilon_x(X,Y; legs) / (2 lol),   x = xi, eta0, D0;
one-body: Q_1: -c_xi Lambda_0(xi) on Z (c_xi = th^xi_perp + L - 79/12), S_1: -c_eta Lambda_0(eta) on psi (c_eta = th^eta_perp - 3L + 3/2),
D_1: -4 n_F (8 on Z, 16 on psi).  Chain: graded cyclic states of length L with M psi's; an odd operator acting at site l carries
(-1)^{#psi before l}.  Relation tested: {Q_1, S_0} + {Q_0, S_1} = 1/2 (xi,eta) D_1 on every cyclic state (L <= 5), exactly."""
import os, json, time, itertools
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import hk2_konishi as HK
C, K, F, OB, T = HO.C, HO.K, HO.F, HO.OB, HO.T
S1 = HO.S1
SB = [np.asarray(m) for m in S1.SB]
SS = [np.asarray(m) for m in S1.SS]
OUTW = os.path.join(H.OUTD, 'w2')
import cq_su11 as S11
LOGSYM = [sp.Integer(1), sp.Symbol('log2'), sp.Symbol('log3'), sp.Symbol('log5'), sp.Symbol('log7')]
Ls = sp.Symbol('log3') - sp.Symbol('log2')
thx, the = sp.symbols('theta^xi_perp theta^eta_perp')
REL = sp.Rational(77, 12) + 2 * (sp.Symbol('log3') - sp.Symbol('log2')) - thx     # (xi+,eta+): th^eta_perp = 77/12 + 2L - th^xi_perp (tau = 0)


def solve_vec(M, target):
    """an exact particular solution x of M x = target (Gaussian rationals; sympy Gauss-Jordan, free parameters 0)"""
    Ms = sp.Matrix(M.shape[0], M.shape[1], lambda i, j: sp.nsimplify(complex(M[i, j]).real) + sp.I * sp.nsimplify(complex(M[i, j]).imag))
    ts = sp.Matrix([sp.nsimplify(complex(x).real) + sp.I * sp.nsimplify(complex(x).imag) for x in target])
    sol, params = Ms.gauss_jordan_solve(ts)
    sol = sol.subs({p: 0 for p in params})
    x = np.array([complex(sp.N(v)) for v in sol])
    assert np.allclose(M @ x, target, atol=1e-9)
    return x


def find_xi_eta():
    zZ, PSI = S11.zZ, S11.PSI
    B = np.column_stack(H.E.BASIS['lamP']).astype(complex)
    Mx = np.column_stack([HK.rho_xi(zZ, B[:, k]) for k in range(B.shape[1])])
    cx = solve_vec(Mx, PSI)
    xi = B @ cx
    Bs = np.column_stack(H.E.BASIS['lamsP']).astype(complex)
    Me = np.array([[complex(PSI @ (SS[4 + J] @ Bs[:, k])) for k in range(Bs.shape[1])] for J in range(6)])
    ce = solve_vec(Me, zZ)
    eta = Bs @ ce
    def integral(v):
        for m in range(1, 13):
            w = m * v
            if np.allclose(w.real, np.rint(w.real), atol=1e-9) and np.allclose(w.imag, np.rint(w.imag), atol=1e-9):
                return np.rint(w.real) + 1j * np.rint(w.imag)
        raise ValueError('no integral multiple')
    xi, eta = integral(xi), integral(eta)            # the engine blocks need Gaussian-integer generators (homogeneous rescaling)
    gxx = np.array([complex(xi @ SB[M] @ xi) for M in range(10)])
    return xi, eta, gxx


def dens(gk, pairs_words, q1, q2):
    out = {}
    for (X, Y), words in pairs_words.items():
        for w in words:
            legs = [S11.leg(w[0], q1), S11.leg(w[1], q2)]
            norm = S11.lol(w[0], q1) * S11.lol(w[1], q2)
            v = K.ups(gk, S11.LET[X], S11.LET[Y], legs)['fin']
            out[(X, Y, w)] = sp.nsimplify(sp.expand(F.symv(v) / 2 / F.symc(norm)))
    return out


def chain_states(L, M):
    """cyclic representatives (lexicographically minimal rotation) of words with M psi's; zero states (graded cyclic
    symmetry kills them) dropped"""
    reps = {}
    for pos in itertools.combinations(range(L), M):
        w = tuple('psi' if i in pos else 'Z' for i in range(L))
        rots = [w[k:] + w[:k] for k in range(L)]
        reps.setdefault(min(rots), w)
    return sorted(reps)


def rot_sign(w, k):
    """sign of the cyclic rotation by k sites (moving the first k letters to the end past the rest)"""
    nf_front = sum(1 for x in w[:k] if x == 'psi'); nf_back = sum(1 for x in w[k:] if x == 'psi')
    return (-1) ** (nf_front * nf_back)


def is_zero_state(w):
    """graded cyclic symmetry: w = rot_k(w) with sign -1 => the cyclic state vanishes"""
    L = len(w)
    return any(w[k:] + w[:k] == w and rot_sign(w, k) == -1 for k in range(1, L))


def canon(w):
    L = len(w)
    best = None
    for k in range(L):
        r = w[k:] + w[:k]
        if best is None or r < best[0]:
            best = (r, rot_sign(w, k))
    return best


def apply_op(state, one, two, odd):
    """state: {word: coeff} (open representatives of cyclic states); one: {letter: [(letter', c)]}; two: {(X,Y): [((Y1,Y2), c)]};
    returns {canonical word: coeff} (planar, periodic: pairs (l, l+1 mod L))"""
    out = {}
    def add(w, c):
        r, s = canon(w)
        if is_zero_state(r):
            return
        out[r] = out.get(r, 0) + s * c
    for w, c0 in state.items():
        L = len(w)
        for l in range(L):
            sg = (-1) ** sum(1 for x in w[:l] if x == 'psi') if odd else 1
            for (y, c) in one.get(w[l], []):
                add(w[:l] + (y,) + w[l + 1:], c0 * c * sg)
        for l in range(L):
            m = (l + 1) % L
            if m == 0:
                # pair (L-1, 0): rotate so that the pair is adjacent at the front: w' = w[L-1:] + w[:L-1]
                wr = w[L - 1:] + w[:L - 1]
                sr = rot_sign(w, L - 1)
                for ((y1, y2), c) in two.get((wr[0], wr[1]), []):
                    add((y1, y2) + wr[2:], c0 * c * sr)
                continue
            sg = (-1) ** sum(1 for x in w[:l] if x == 'psi') if odd else 1
            for ((y1, y2), c) in two.get((w[l], w[m]), []):
                add(w[:l] + (y1, y2) + w[m + 1:], c0 * c * sg)
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def run(log=print):
    HO.setup()
    t0 = time.time()
    xi, eta, gxx = find_xi_eta()
    pairing = complex(xi @ eta)
    qx = complex(PSIcoef(HK.rho_xi(S11.zZ, xi)))
    c_eta_vec = np.array([complex(S11.PSI @ (SS[4 + J] @ eta)) for J in range(6)])
    se = complex(c_eta_vec @ S11.eZ / (S11.zZ @ S11.eZ))
    assert np.allclose(c_eta_vec, se * S11.zZ), 'Lambda_0(eta) psi not along Z'
    n_eta = -1
    log('   xi, eta found: Gamma(xi,xi) max %.1e, (xi,eta) = %s, q_xi = %s, s_eta = %s' % (abs(gxx).max(), pairing, qx, se))
    good = [q for q in S11.NULLS if abs(S11.lol('psi', q)) > 1e-9]
    q1, q2 = good[0], good[1]
    PW_Q = {('Z', 'Z'): [('Z', 'psi'), ('psi', 'Z')], ('Z', 'psi'): [('psi', 'psi')], ('psi', 'Z'): [('psi', 'psi')]}
    PW_S = {('psi', 'psi'): [('Z', 'psi'), ('psi', 'Z')], ('Z', 'psi'): [('Z', 'Z')], ('psi', 'Z'): [('Z', 'Z')]}
    PW_D = {(a, b): ([(a, b)] if a == b else [(a, b), (b, a)]) for a in ('Z', 'psi') for b in ('Z', 'psi')}
    hQ = dens(('xi', xi), PW_Q, q1, q2)
    log('   h_Q %s (%.0f s)' % ({str(k): str(v) for k, v in hQ.items()}, time.time() - t0))
    hS = dens(('eta0', eta), PW_S, q1, q2)
    log('   h_S %s (%.0f s)' % ({str(k): str(v) for k, v in hS.items()}, time.time() - t0))
    hD = dens(('D0',), PW_D, q1, q2)
    log('   h_D %s (%.0f s)' % ({str(k): str(v) for k, v in hD.items()}, time.time() - t0))
    # second kinematic point: constancy of the densities
    hQ2 = dens(('xi', xi), PW_Q, good[2], good[3]); hS2 = dens(('eta0', eta), PW_S, good[2], good[3])
    const = all(sp.simplify(hQ[k] - hQ2[k]) == 0 for k in hQ) and all(sp.simplify(hS[k] - hS2[k]) == 0 for k in hS)
    c_xi = thx + Ls - sp.Rational(79, 12)
    c_eta = the - 3 * Ls + sp.Rational(3, 2)
    qxs, ses = F.symc(qx), F.symc(n_eta * se)
    Q0one = {'Z': [('psi', qxs)]}
    S0one = {'psi': [('Z', ses)]}
    Q1one = {'Z': [('psi', -c_xi * qxs)]}
    S1one = {'psi': [('Z', -c_eta * ses)]}
    D1one = {'Z': [('Z', -8)], 'psi': [('psi', -16)]}
    def two(h):
        out = {}
        for (X, Y, w), v in h.items():
            if v != 0:
                out.setdefault((X, Y), []).append((w, v))
        return out
    Q1two, S1two, D1two = two(hQ), two(hS), two(hD)
    res = {'xi': str(np.round(xi, 6).tolist()), 'eta': str(np.round(eta, 6).tolist()), '(xi,eta)': str(pairing),
           'q_xi': str(qx), 's_eta n_eta': str(n_eta * se), 'densities constant on shell (two kinematic points)': const,
           'h_Q': {str(k): str(v) for k, v in hQ.items()}, 'h_S': {str(k): str(v) for k, v in hS.items()},
           'h_D': {str(k): str(v) for k, v in hD.items()}}
    # classical relation {Q_0, S_0} on letters: Z -> q s Z, psi -> s q psi
    chk = {}
    allok = True
    for Lc in range(2, 6):
        for M in range(0, Lc + 1):
            for w in chain_states(Lc, M):
                if is_zero_state(w):
                    continue
                st = {w: sp.Integer(1)}
                q0 = (Q0one, {}, True); s0 = (S0one, {}, True)
                q1 = (Q1one, Q1two, True); s1 = (S1one, S1two, True)
                d1 = (D1one, D1two, False)
                def AB(a, b):
                    x = apply_op(st, *a)
                    return apply_op(x, *b) if x else {}
                terms = [AB(s0, q1), AB(q1, s0), AB(s1, q0), AB(q0, s1)]       # Q1 S0 + S0 Q1 + Q0 S1 + S1 Q0
                tot = {}
                for t in terms:
                    for kk, v in t.items():
                        tot[kk] = tot.get(kk, 0) + v
                d = apply_op(st, *d1)
                rel = {}
                for kk in set(tot) | set(d):
                    r = sp.simplify(sp.expand((tot.get(kk, 0) - sp.Rational(1, 2) * F.symc(pairing) * d.get(kk, 0)).subs(the, REL)))
                    if r != 0:
                        rel[str(kk)] = str(r)
                ok = not rel
                allok &= ok
                if not ok or Lc <= 3:
                    chk['L%d M%d %s' % (Lc, M, ''.join('p' if x == 'psi' else 'Z' for x in w))] = rel if rel else 'relation holds'
    res['{Q_1,S_0} + {Q_0,S_1} - 1/2 (xi,eta) D_1 on cyclic states L <= 5'] = chk
    res['relation holds on every state'] = allok
    res['seconds'] = round(time.time() - t0, 1)
    return res


def PSIcoef(v):
    """coefficient of PSI in a lambda_+ letter vector v (v = c PSI asserted)"""
    c = complex(np.vdot(S11.PSI, v) / np.vdot(S11.PSI, S11.PSI))
    assert np.allclose(v, c * S11.PSI), 'not along PSI'
    return c


if __name__ == '__main__':
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'O_su11QS.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
