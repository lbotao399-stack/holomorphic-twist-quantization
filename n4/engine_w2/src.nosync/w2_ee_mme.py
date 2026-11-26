"""Lane W2 session 2, item (b), tree level: the classical master equation along (eta_+, eta_-) and (eta_+, eta_+') in frame Psi,
with the two-position bracket of w2dens2 (gated against graded antisymmetry), and S^(2)_Psi at the x-dependent Killing spinors
eps_i(x) = rho(x) eta_i:
    X := {S(eta1), S(eta2)} - Q S^(2)_Psi(eps1, eps2)  =  S([eta1, eta2])   (fit onto S(K_{e_r}), S(Delta), S(M_ij), S(R_ij), S(P_{e_r}))
S(eta) = s0(eta) + sum_mu x^mu S_2(rho(e_mu) eta) (parity 0 pieces), S^(2)_Psi(eps1,eps2) = sum_{mu,nu} x^mu x^nu S^(2)_Psi(rho_mu eta1, rho_nu eta2).
NEG: without the cbar cbar term of S^(2)_Psi."""
import os, json, time
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dens2 as D2, w2dfun as DF, w2eng as WE, w2sym as WS
import w2_xieta as XE, w2_KP as KP
import w2_run_eng1 as R1, w2_run_eng2 as R2_
SA, SO = H.SA, H.SO
SS = [np.asarray(m) for m in H.S1.SS]
OUTW = os.path.join(H.OUTD, 'w2')


def pf_to_mm(mm, F):
    """translation-invariant PF (monomial ()) -> mode-model functional (same value convention)"""
    out = None
    for (s1, s2, blk) in F.d.get((), []):
        cache = {}
        def fn(i, j, p1, p2, blk=blk, cache=cache):
            key = (tuple(np.asarray(p1).tolist()), tuple(np.asarray(p2).tolist()))
            if key not in cache:
                cache[key] = blk(np.asarray(p1, dtype=complex), np.asarray(p2, dtype=complex))
            return complex(cache[key][i, j])
        q = mm.quad(s1, s2, fn)
        out = q if out is None else out + q
    return out


def S_eta_parts(eta):
    eta = np.asarray(eta, dtype=complex)
    s0 = DF.s0(eta)
    parts = [DF.S_xi(SS[mu] @ eta) for mu in range(4)]
    full = s0
    for mu in range(4):
        full = full + parts[mu].times_x(mu)
    return s0, parts, full


def bracket_SS(eta1, eta2, log=print):
    """{S(eta1), S(eta2)} = {s0(eta1), S(eta2)} + sum_mu {x^mu S_2(rho_mu eta1), S(eta2)}  (first argument parity 0)"""
    t0 = time.time()
    s0a, pa, _ = S_eta_parts(eta1)
    _, _, Sb = S_eta_parts(eta2)
    g0 = D.gpoly(lambda mm: pf_to_mm(mm, s0a), 0)
    X = D.brd(g0, 0, Sb)
    gates = {}
    for mu in range(4):
        gm = D.gpoly(lambda mm, mu=mu: pf_to_mm(mm, pa[mu]), 0)
        X = X + D2.brd_x(gm, 0, mu, Sb)
        if mu == 0:
            gates['gpoly'] = gm
    log('   {S(eta1),S(eta2)} built %.0f s' % (time.time() - t0))
    return X, gates


def antisym_gate(eta1, eta2, cfgs):
    """{x^mu A, B} two ways (B translation invariant): brd_x(gA, mu, B) and s(0,0) brd(gB, B-parity 0, x^mu A)"""
    _, pa, _ = S_eta_parts(eta1)
    s0b, _, _ = S_eta_parts(eta2)
    gA = D.gpoly(lambda mm: pf_to_mm(mm, pa[1]), 0)
    gB = D.gpoly(lambda mm: pf_to_mm(mm, s0b), 0)
    X1 = D2.brd_x(gA, 0, 1, s0b)
    X2 = D.brd(gB, 0, pa[1].times_x(1)).scale(KP.sgn(0, 0))
    mx = 0.0; sc = 0.0
    for (t1, u1, t2, u2, p) in cfgs:
        a = np.array(D.canon_vec(X1, t1, u1, t2, u2, p)); b = np.array(D.canon_vec(X2, t1, u1, t2, u2, p))
        mx = max(mx, float(np.abs(a - b).max())); sc = max(sc, float(np.abs(a).max()))
    return {'max |brd_x - s brd|': mx, 'scale': sc}


def run(log=print):
    t0 = time.time()
    qp = D.qpoly()
    R = np.random.default_rng(17)
    def rpol(t):
        B = H.E.BASIS[t]
        while True:
            c = R.integers(-2, 3, size=len(B))
            if c.any():
                return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
    cfgs = [(t1, rpol(t1), t2, rpol(t2), R1.MOMS[R.integers(0, 6)]) for (t1, t2) in R1.BOS for _ in range(4)]
    out = {}
    ETA = R2_.ETA
    pairs = {'(eta+,eta-)': (ETA['P1'], ETA['M1']), "(eta+,eta+')": (ETA['P1'], SO.eta_generic('P', coef=(2, 1, 0, -1, 1, -2, 1, 1)))}
    out['antisymmetry gate of the two-position bracket'] = antisym_gate(ETA['P1'], ETA['M1'], cfgs[:30])
    log('   gate %s' % out['antisymmetry gate of the two-position bracket'])
    gens = {'Delta': DF.S_Delta()}
    for r in range(4):
        gens['K%d' % r] = DF.S_K(np.eye(4)[r])
        gens['P%d' % r] = DF.S_P(np.eye(4)[r])
    for (i, j) in XE.OMB:
        gens['M%d%d' % (i, j)] = DF.S_M(XE.antis(4, i, j))
    for (i, j) in XE.RBS:
        gens['R%d%d' % (i, j)] = DF.S_R(XE.antis(6, i, j))
    for tag, (e1, e2) in pairs.items():
        Xb, _ = bracket_SS(e1, e2, log)
        for cb in (True, False):
            S2 = D.PF()
            for mu in range(4):
                for nu in range(4):
                    S2 = DF.from_terms(WE.s2_terms(SS[mu] @ np.asarray(e1), SS[nu] @ np.asarray(e2), cb), mono=(mu, nu), F=S2)
            X = Xb + D.Qd(S2, qp).scale(-1)
            coef, res, scale = XE.fit_bracket({'X': X, 'gens': gens}, cfgs)
            out['%s %s' % (tag, 'with cbar cbar term' if cb else 'NEG without cbar cbar term')] = {
                'fit residual': res, 'scale': scale, 'coefficients': {k: str(v) for k, v in coef.items() if abs(v) > 1e-9}}
            log('   %s cbcb=%s: residual %.2e scale %.1f coefs %s' % (tag, cb, res, scale, {k: v for k, v in coef.items() if abs(v) > 1e-9}))
        b_pred = np.array([complex(np.asarray(e1) @ SS[m].T @ np.asarray(e2)) for m in range(4)])
        out[tag + ' Gamma*(eta1,eta2)|_V (for comparison)'] = str(np.round(b_pred, 6).tolist())
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A_ee_mme.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
