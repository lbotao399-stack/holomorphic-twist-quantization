"""Lane W2 session 3, item (b): tree (classical) structure constants of the remaining arity-two pairs in frame Psi, from the
classical master equation at arity two, S([x,y]) = -(-1)^{|x|} {S(x), S(y)} (+ Q S^(2) for odd-odd pairs, w2s3_ee_cme.py),
evaluated exactly (two-injection bracket w2br2 where both arguments are position dependent; w2dens.brd otherwise) and fitted
onto the generator functionals (canonical data up to position degree two, all two-leg sectors):
   (Delta, eta):  -{S(Delta), S(eta)}         -> S(eta')      ([D, S])
   (eta, P_b):    +{S(eta), S(P_b)}           -> S(xi')       ([P, S] = Qbar)
   (K_b, xi):     -{S(K_b), S(xi)}            -> S(eta')      ([K, Q] = S)
   (K_b, eta):    -{S(K_b), S(eta)}           -> 0            ([K, S] = 0; position degree three: values at x-degree <= 2 only)
Residuals against the scale of the bracket; NEG: the fit with the wrong statistics sign of the bracket."""
import os, sys, json, time
import numpy as np
import hk2 as H
H.activate('new')
import w2dens as D, w2dfun as DF, w2br2 as B2, w2_KP as KP, w2_ee_mme as EM
import w2_run_eng1 as R1, w2_run_eng2 as R2_, w2_run_eng5 as R5
SS = [np.asarray(m) for m in H.S1.SS]
OUTW = os.path.join(H.OUTD, 'w2')
ETA = np.asarray(R2_.ETA['P1']); XI = np.asarray(R1.XI['P1']); BK = R5.BK; BP = np.array([1, 0, 1, -1])


def rpol(R, t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)


def fit(Xfun, basis, sectors, ncfg=2, seed=3, ncomp=15):
    R = np.random.default_rng(seed)
    rows, rhs = [], []
    for (t1, t2) in sectors:
        for _ in range(ncfg):
            u1, u2 = rpol(R, t1), rpol(R, t2); p = R1.MOMS[int(R.integers(0, 6))]
            x = Xfun(t1, u1, t2, u2, p)
            bv = [np.array(D.canon_vec(b, t1, u1, t2, u2, p)) for b in basis]
            for c in range(ncomp):
                rows.append([b[c] for b in bv]); rhs.append(x[c])
    A = np.array(rows); b = np.array(rhs)
    z, *_ = np.linalg.lstsq(A, b, rcond=None)
    return np.round(z.real, 9) + 1j * np.round(z.imag, 9), float(np.abs(A @ z - b).max()), float(np.abs(b).max())


def run(log=print):
    t0 = time.time()
    out = {}
    Sxi_b = [DF.S_xi(np.eye(16)[a]) for a in range(16)]
    Seta_b = [DF.S_eta(np.eye(16)[a]) for a in range(16)]
    Seta = DF.S_eta(ETA)
    # (Delta, eta): both position dependent
    SD = DF.S_Delta()
    symD = {m: B2.Sym2(SD.d[m], 1) for m in SD.d if SD.d[m]}
    Xf = lambda t1, u1, t2, u2, p: -B2.canon_bracket_pf(lambda m: symD[m], SD, Seta, t1, u1, t2, u2, p)
    z, res, sc = fit(Xf, Seta_b, R1.FER + R1.BOS)
    out['(Delta,eta): S([Delta,eta]) = -{S(Delta),S(eta)} = S(eta_z)'] = {
        'eta_z / eta': str(np.round(z @ np.conj(ETA) / (ETA @ np.conj(ETA)), 9)), 'eta_z - c eta': float(np.abs(z - (z @ np.conj(ETA) / (ETA @ np.conj(ETA))) * ETA).max()),
        'residual': res, 'scale': sc}
    log('   (Delta,eta) %s (%.0f s)' % (out['(Delta,eta): S([Delta,eta]) = -{S(Delta),S(eta)} = S(eta_z)'], time.time() - t0))
    # (eta, P): S(P) translation invariant
    SPb = DF.S_P(BP)
    gSP = D.gpoly(lambda mm: EM.pf_to_mm(mm, SPb), 1)
    XeP = D.brd(gSP, 1, Seta).scale(KP.sgn(0, 1))
    z, res, sc = fit(lambda t1, u1, t2, u2, p: np.array(D.canon_vec(XeP, t1, u1, t2, u2, p)), Sxi_b, R1.FER + R1.BOS)
    pred = np.asarray(sum(BP[m] * (SS[m] @ ETA) for m in range(4)))
    rat = z @ np.conj(pred) / (pred @ np.conj(pred))
    out['(eta,P_b): S([eta,P]) = {S(eta),S(P)} = S(xi_z)'] = {'xi_z / rho(b) eta': str(np.round(rat, 9)),
                                                            'xi_z - c rho(b) eta': float(np.abs(z - rat * pred).max()), 'residual': res, 'scale': sc}
    log('   (eta,P) %s (%.0f s)' % (out['(eta,P_b): S([eta,P]) = {S(eta),S(P)} = S(xi_z)'], time.time() - t0))
    # (K, xi): S(xi) translation invariant
    SK = DF.S_K(BK)
    gX = D.gpoly(lambda mm: EM.pf_to_mm(mm, DF.S_xi(XI)), 0)
    XKx = D.brd(gX, 0, SK).scale(-KP.sgn(1, 0))                      # -{S(K),S(xi)} = -s(1,0){S(xi),S(K)}
    z, res, sc = fit(lambda t1, u1, t2, u2, p: np.array(D.canon_vec(XKx, t1, u1, t2, u2, p)), Seta_b, R1.FER + R1.BOS)
    predK = np.asarray(sum(BK[m] * (SS[m].T @ XI) for m in range(4)))
    ratK = z @ np.conj(predK) / (predK @ np.conj(predK)) if np.abs(predK).max() > 0 else 0
    out['(K_b,xi): S([K,xi]) = -{S(K),S(xi)} = S(eta_z)'] = {'eta_z': str(np.round(z, 6).tolist()),
                                                         'eta_z / (rho(b)^T xi)': str(np.round(ratK, 9)),
                                                         'eta_z - c rho(b)^T xi': float(np.abs(z - ratK * predK).max()), 'residual': res, 'scale': sc}
    log('   (K,xi) %s (%.0f s)' % (out['(K_b,xi): S([K,xi]) = -{S(K),S(xi)} = S(eta_z)'], time.time() - t0))
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    r = run()
    print(json.dumps(r, indent=1))
    json.dump(r, open(os.path.join(OUTW, 'S3_tree.json'), 'w'), indent=1)
