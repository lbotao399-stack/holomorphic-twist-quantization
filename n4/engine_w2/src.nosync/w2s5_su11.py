"""Lane W2 session 5, item (a): the su(1|1) relation {Q,S} at order hbar from L o L = 0, every piece evaluated.

L o L = 0 (Cor. c8-homotopy) in arity two along (xi, eta), order hbar, on an arity-zero input O:
   {L_0(xi), L_1(eta)} + {L_1(xi), L_0(eta)} = sigma L_1([xi,eta]) + [L^(0)_0, L^(2)_1(xi,eta)] + [L^(0)_1, L^(2)_0(xi,eta)],
   [xi, eta] = c_D Delta + M_om + R_r (gate G-MME(xi,eta)), sigma fixed by the same identity at order hbar^0.
Pieces evaluated here on the su(1|1) states (letters Z, psi at x_O = 0, no derivatives):
 (P1) sigma from the tree identity on the letters A_perp: S_0 Q_0 (iota_w A) = sum_J M_{wJ} A_J, M = n_xi n_eta [(rho(e_I) xi, rho(e_J) eta)],
      M = sigma (c_D D_0 1 + r), r antisymmetric (so(6)), D_0 = 2 (Weyl weight term of S(Delta)): sigma c_D = tr M / (6 D_0);
      c_D, omega, r from the exact fit X = {S(xi),S(eta)} - Q S^(2)_Psi(xi, rho(x) eta) onto S(Delta), S(M), S(R) (w2_xieta).
 (P2) L^(2)_0(xi,eta) O(0) = +-{S^(2)_Psi(xi, rho(x) eta), O(0)}: every term of S^(2)_Psi carries one position monomial x^mu
      (rho(x) eta = x^mu rho(e_mu) eta; c-bar c-bar term with u_12 = Gamma(xi, rho(x) eta)|_V), so it vanishes on underived letters at 0.
 (P3) L^(0)_1 on the su(1|1) pairs: arity-zero special-edge cycles [eps^0] (op_kern.arity0) into every two-leg output of ghost number one
      (c, Y), Y in {A_V, A_perp, lambda_+-, cbar^*}: evaluated (expected 0: no letter carries the R-weight of the pair).
 (P4) [L^(0)_0, L^(2)_1] O = L^(0)_0 (L^(2)_1 O): L^(0)_0-exact; on on-shell legs its free part is the free equation of motion (0), its
      interacting part changes the length (order g^3).  Not evaluated (structural).
 (P5) the chain relation with the recomputed two-letter kernels and one-body terms, target sigma c_D D_1 (sigma from P1) and the control
      target -sigma c_D D_1, on every graded cyclic state L <= LMAX; and the two-site density identity (exact, symbolic)."""
import os, sys, json, time, itertools
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import hk2_konishi as HK
import w2_su11QS as SQ
K, F = HO.K, HO.F
S11 = SQ.S11
OUT = os.path.join(H.OUTD, 'w2')
SS = SQ.SS
LMAX = int(os.environ.get('W2S5_LMAX', '7'))


def letter_tree(xi, eta):
    """P1: the 6x6 matrix of S_0 Q_0 on A_perp letters and the tree constants"""
    zZ = S11.zZ
    q = SQ.PSIcoef(HK.rho_xi(zZ, xi))
    cvec = np.array([complex(S11.PSI @ (SS[4 + J] @ eta)) for J in range(6)])
    se = complex(cvec @ S11.eZ / (zZ @ S11.eZ))
    n_xi, n_eta = 1, -1                                   # calibration of task TK1 (mode model, manuscript bracket)
    M = np.array([[n_xi * n_eta * complex((SS[4 + J] @ eta) @ HK.rho_xi(HK.e6(I), xi)) for J in range(6)] for I in range(6)])
    sym = 0.5 * (M + M.T); asym = 0.5 * (M - M.T)
    mu = np.trace(sym) / 6
    iso = bool(np.allclose(sym, mu * np.eye(6), atol=1e-10))
    QS_Z = complex(zZ @ M @ S11.eZ / (zZ @ S11.eZ))        # S_0 Q_0 Z = (z^T M)_J A_J, coefficient of Z
    zb = np.conj(zZ)
    QZb = HK.rho_xi(zb, xi)
    QS_Zb = complex(zb @ M @ np.conj(S11.eZ) / (zb @ np.conj(S11.eZ)))
    return {'q_xi': q, 'n_eta s_eta': n_eta * se, 'M sym part isotropic': iso, 'mu = tr M / 6': complex(mu),
            'Q_0 Zbar = lambda_{rho(zbar) xi} (max abs)': float(np.abs(QZb).max()),
            'S_0 Q_0 Z coefficient': QS_Z, 'S_0 Q_0 Zbar coefficient': QS_Zb, 'antisym part max': float(np.abs(asym).max())}


def bracket_fit(xi, eta, log=print):
    """c_D, omega, r of [xi, eta] (tree identity G-MME(xi,eta), exact fit on 4 configurations per bosonic sector pair)"""
    import w2_xieta as XE
    import w2_run_eng1 as R1
    tree = XE.build_tree(xi, eta, log)
    R = np.random.default_rng(77)
    def rpol(t):
        B = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
    cfgs = []
    for (t1, t2) in R1.BOS:
        for _ in range(4):
            p = R1.MOMS[R.integers(0, len(R1.MOMS))]
            cfgs.append((t1, rpol(t1), t2, rpol(t2), p))
    coef, res, scale = XE.fit_bracket(tree, cfgs)
    om = sum(complex(coef['M%d%d' % ij]) * XE.antis(4, *ij) for ij in XE.OMB)
    rr = sum(complex(coef['R%d%d' % ij]) * XE.antis(6, *ij) for ij in XE.RBS)
    return {'c_D': complex(coef['Delta']), 'fit residual': res, 'scale': scale, 'omega': om, 'r': rr}


def s2_position_degrees(xi, eta):
    """P2: position-monomial degrees of the terms of S^(2)_Psi(xi, rho(x) eta) (w2dfun.S2_xieta, c-bar c-bar term included)"""
    import w2dfun as DF
    F2 = DF.S2_xieta(xi, eta, cbcb=True)
    degs = sorted({len(k) for k in F2.d})
    return degs, sum(len(v) for v in F2.d.values())


def arity0_su11(nrand=3, seed=5):
    """P3: [eps^0] special-edge cycles (no generator) of the su(1|1) pairs into (c, Y) outputs, both leg orders"""
    R = np.random.default_rng(seed)
    out = {}
    mx = 0.0
    pairs = [('Z', 'Z'), ('Z', 'psi'), ('psi', 'Z'), ('psi', 'psi')]
    ytypes = ['AV', 'AW', 'lamP', 'lamM', 'cbs']
    moms = [np.array([1, 2, -1, 1], dtype=complex), np.array([0, 1, 2, -1], dtype=complex), np.array([2, -1, 1, 0], dtype=complex)]
    for (X, Y) in pairs:
        for yt in ytypes:
            vals = []
            for k in range(nrand):
                B = H.E.BASIS[yt]
                c = R.integers(-2, 3, size=len(B))
                while not c.any():
                    c = R.integers(-2, 3, size=len(B))
                yv = sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
                yv = yv[:4] if yt == 'AV' else (yv[4:] if yt == 'AW' else yv)     # leg (slot) vectors
                q1, q2 = moms[k % 3], moms[(k + 1) % 3]
                for legs in ([('c', np.ones(1, complex), q1), (yt, yv, q2)], [(yt, yv, q1), ('c', np.ones(1, complex), q2)]):
                    v = F.symv(K.arity0(S11.LET[X], S11.LET[Y], legs)['fin'])
                    a = abs(complex(sp.N(v.subs({sp.Symbol('log%d' % n): float(np.log(n)) for n in (2, 3, 5, 7)})))) if v != 0 else 0.0
                    vals.append(a); mx = max(mx, a)
            out['%s%s -> (c,%s)' % (X, Y, yt)] = max(vals)
    return out, mx


def chain_relation(hQ, hS, hD, qx, se, pairing, sigma, Lmax, REL):
    c_xi = SQ.thx + SQ.Ls - sp.Rational(79, 12)
    c_eta = SQ.the - 3 * SQ.Ls + sp.Rational(3, 2)
    Q0 = ({'Z': [('psi', qx)]}, {}, True); S0 = ({'psi': [('Z', se)]}, {}, True)
    Q1 = ({'Z': [('psi', -c_xi * qx)]}, hQ, True); S1 = ({'psi': [('Z', -c_eta * se)]}, hS, True)
    D1 = ({'Z': [('Z', -8)], 'psi': [('psi', -16)]}, hD, False)
    def AB(st, a, b):
        x = SQ.apply_op(st, *a)
        return SQ.apply_op(x, *b) if x else {}
    fails, nst = {}, 0
    for L in range(2, Lmax + 1):
        for M in range(0, L + 1):
            for w in SQ.chain_states(L, M):
                if SQ.is_zero_state(w):
                    continue
                nst += 1
                st = {w: sp.Integer(1)}
                tot = {}
                for t in (AB(st, S0, Q1), AB(st, Q1, S0), AB(st, S1, Q0), AB(st, Q0, S1)):
                    for k, v in t.items():
                        tot[k] = tot.get(k, 0) + v
                d = SQ.apply_op(st, *D1)
                bad = {}
                for k in set(tot) | set(d):
                    r = sp.simplify(sp.expand((tot.get(k, 0) - sigma * sp.Rational(1, 2) * pairing * d.get(k, 0)).subs(SQ.the, REL)))
                    if r != 0:
                        bad[''.join('p' if x == 'psi' else 'Z' for x in k)] = str(r)
                if bad:
                    fails['L%d M%d %s' % (L, M, ''.join('p' if x == 'psi' else 'Z' for x in w))] = bad
    return fails, nst


def density_identity(hQ, hS, hD, qx, se, REL):
    """two-site operator {h_Q, S_0} + {Q_0, h_S} - (c_xi + c_eta) q s 1 on the open pair (no wrap), as a 4x4 matrix in the basis
    ZZ, Zpsi, psiZ, psipsi with the chain sign rule; compared with the two-site D_1 density (one-body split 1/2 per bond)"""
    basis = [('Z', 'Z'), ('Z', 'psi'), ('psi', 'Z'), ('psi', 'psi')]
    def act_open(state, one, two, odd):
        out = {}
        for w, c0 in state.items():
            for l in range(2):
                sg = (-1) ** sum(1 for x in w[:l] if x == 'psi') if odd else 1
                for (y, c) in one.get(w[l], []):
                    ww = w[:l] + (y,) + w[l + 1:]
                    out[ww] = out.get(ww, 0) + c0 * c * sg
            for ((y1, y2), c) in two.get((w[0], w[1]), []):
                out[(y1, y2)] = out.get((y1, y2), 0) + c0 * c
        return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}
    Q0 = ({'Z': [('psi', qx)]}, {}, True); S0 = ({'psi': [('Z', se)]}, {}, True)
    hQo = ({}, hQ, True); hSo = ({}, hS, True)
    hD2 = ({'Z': [('Z', -4)], 'psi': [('psi', -8)]}, hD, False)            # one-body -8, -16 split over the two bonds of a site
    c_xi = SQ.thx + SQ.Ls - sp.Rational(79, 12); c_eta = SQ.the - 3 * SQ.Ls + sp.Rational(3, 2)
    C = sp.expand(((c_xi + c_eta) * qx * se).subs(SQ.the, REL))
    def AB(st, a, b):
        x = act_open(st, *a)
        return act_open(x, *b) if x else {}
    Rm = sp.zeros(4, 4); Dm = sp.zeros(4, 4)
    for j, w in enumerate(basis):
        st = {w: sp.Integer(1)}
        tot = {}
        for t in (AB(st, S0, hQo), AB(st, hQo, S0), AB(st, hSo, Q0), AB(st, Q0, hSo)):
            for k, v in t.items():
                tot[k] = tot.get(k, 0) + v
        dd = act_open(st, *hD2)
        for i, w2 in enumerate(basis):
            Rm[i, j] = sp.simplify(tot.get(w2, 0) - (C if i == j else 0))
            Dm[i, j] = sp.simplify(dd.get(w2, 0))
    return Rm, Dm, C


def main(log=print):
    HO.setup()
    t0 = time.time()
    res = {}
    xi, eta, gxx = SQ.find_xi_eta()
    pairing = complex(xi @ eta)
    res['(xi,eta)'] = str(pairing)
    old = json.load(open(os.path.join(OUT, 'O_su11QS.json')))
    # densities recomputed (two kinematic points) and compared with the session-2 file
    good = [q for q in S11.NULLS if abs(S11.lol('psi', q)) > 1e-9]
    PW_Q = {('Z', 'Z'): [('Z', 'psi'), ('psi', 'Z')], ('Z', 'psi'): [('psi', 'psi')], ('psi', 'Z'): [('psi', 'psi')]}
    PW_S = {('psi', 'psi'): [('Z', 'psi'), ('psi', 'Z')], ('Z', 'psi'): [('Z', 'Z')], ('psi', 'Z'): [('Z', 'Z')]}
    PW_D = {(a, b): ([(a, b)] if a == b else [(a, b), (b, a)]) for a in ('Z', 'psi') for b in ('Z', 'psi')}
    hQd = SQ.dens(('xi', xi), PW_Q, good[0], good[1]); hSd = SQ.dens(('eta0', eta), PW_S, good[0], good[1])
    hDd = SQ.dens(('D0',), PW_D, good[0], good[1])
    hQd2 = SQ.dens(('xi', xi), PW_Q, good[2], good[3]); hSd2 = SQ.dens(('eta0', eta), PW_S, good[2], good[3])
    same_old = all(str(v) == old['h_Q'][str(k)] for k, v in hQd.items()) and all(str(v) == old['h_S'][str(k)] for k, v in hSd.items()) \
        and all(str(v) == old['h_D'][str(k)] for k, v in hDd.items())
    const = all(sp.simplify(hQd[k] - hQd2[k]) == 0 for k in hQd) and all(sp.simplify(hSd[k] - hSd2[k]) == 0 for k in hSd)
    res['densities recomputed = O_su11QS.json'] = same_old
    res['densities constant on shell (second kinematic point)'] = const
    def two(h):
        o = {}
        for (X, Y, w), v in h.items():
            if v != 0:
                o.setdefault((X, Y), []).append((w, v))
        return o
    hQ, hS, hD = two(hQd), two(hSd), two(hDd)
    log('   densities %.0f s' % (time.time() - t0))
    # P1
    lt = letter_tree(xi, eta)
    res['P1 letter tree data'] = {k: str(v) for k, v in lt.items()}
    D0 = 2
    sigma_cD = complex(lt['mu = tr M / 6']) / D0
    log('   P1: mu %s, sigma c_D %s (%.0f s)' % (lt['mu = tr M / 6'], sigma_cD, time.time() - t0))
    bf = bracket_fit(xi, eta, log)
    cD = bf['c_D']
    sigma = sigma_cD / cD
    # R_0 on Z from the antisymmetric part: M = sigma(c_D D_0 + r)
    rZ = (complex(lt['S_0 Q_0 Z coefficient']) / sigma) - cD * D0
    res['P1 bracket fit'] = {'c_D': str(cD), 'c_D/(xi,eta)': str(cD / pairing), 'fit residual': bf['fit residual'], 'scale': bf['scale'],
                             'omega (rounded)': str(np.round(bf['omega'], 6).tolist()), 'r (rounded)': str(np.round(bf['r'], 6).tolist())}
    res['P1 sigma = (tr M/6) / (c_D D_0)'] = str(np.round(sigma, 12))
    res['P1 R_0(Z) = S_0Q_0 Z / sigma - c_D D_0'] = str(np.round(rZ, 12))
    # eigenvalue of r^T on zZ (convention-free magnitude check)
    rr = bf['r']
    ev = complex(S11.zZ @ (rr @ S11.eZ)) / complex(S11.zZ @ S11.eZ)
    ev2 = complex(S11.zZ @ (rr.T @ S11.eZ)) / complex(S11.zZ @ S11.eZ)
    res['P1 r on Z (both index conventions)'] = [str(np.round(ev, 9)), str(np.round(ev2, 9))]
    log('   P1: c_D %s, sigma %s, R_0(Z) %s, r(Z) %s / %s (%.0f s)' % (cD, sigma, rZ, ev, ev2, time.time() - t0))
    # P2
    degs, nterms = s2_position_degrees(xi, eta)
    res['P2 S^(2)_Psi(xi, rho(x) eta): position degrees of the terms'] = {'degrees': degs, 'terms': nterms}
    # P3
    a0, mx = arity0_su11()
    res['P3 L_1^(0) su(1|1) pairs into (c,Y) outputs, max abs'] = a0
    res['P3 max'] = mx
    log('   P3 max %.2e (%.0f s)' % (mx, time.time() - t0))
    # P5
    qxs = F.symc(lt['q_xi']); ses = F.symc(lt['n_eta s_eta'])
    sig_s = sp.Integer(int(round(sigma.real)))
    fails, nst = chain_relation(hQ, hS, hD, qxs, ses, F.symc(pairing), sig_s, LMAX, SQ.REL)
    fails_neg, _ = chain_relation(hQ, hS, hD, qxs, ses, F.symc(pairing), -sig_s, LMAX, SQ.REL)
    res['P5 chain: states tested'] = nst
    res['P5 chain: target sigma c_D D_1, failures'] = fails
    res['P5 chain: NEG target -sigma c_D D_1, number of failing states'] = len(fails_neg)
    Rm, Dm, C = density_identity(hQ, hS, hD, qxs, ses, SQ.REL)
    res['P5 density: C = (c_xi + c_eta) q s'] = str(C)
    res['P5 density: {h_Q,S_0}+{Q_0,h_S} - C (basis ZZ,Zp,pZ,pp; columns = inputs)'] = [[str(x) for x in Rm.row(i)] for i in range(4)]
    res['P5 density: D_1 bond density'] = [[str(x) for x in Dm.row(i)] for i in range(4)]
    res['P5 density: R - sigma c_D D_1 bond'] = [[str(sp.simplify(Rm[i, j] - sig_s * sp.Rational(1, 2) * F.symc(pairing) * Dm[i, j])) for j in range(4)] for i in range(4)]
    res['seconds'] = round(time.time() - t0, 1)
    log('   P5: %d states, failures %d, NEG failures %d (%.0f s)' % (nst, len(fails), len(fails_neg), time.time() - t0))
    return res


if __name__ == '__main__':
    r = main()
    json.dump(r, open(os.path.join(OUT, 'S5_su11_rel.json'), 'w'), indent=1, default=str)
    print(json.dumps({k: (v if not isinstance(v, dict) or len(str(v)) < 600 else str(v)[:600]) for k, v in r.items()}, indent=1, default=str)[:6000])
