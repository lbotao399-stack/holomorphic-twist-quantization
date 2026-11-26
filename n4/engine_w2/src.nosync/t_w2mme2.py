"""G-MME(xi,eta): S([xi,eta]) = {S(xi),S(eta)} - Q S^(2)(xi, rho(x)eta), exact fit onto S(Delta), S(M_ij), S(R_ij);
negative controls: S(K_b) without s_{K_b}Psi, S(eta) without s0 (Q S != 0), S^(2) without the cbar cbar vertex."""
import time, json, numpy as np
import hk2 as H
H.activate('new')
import w2_xieta as XE, w2dens as D, w2dfun as DF, w2_run_eng1 as R1, w2_run_eng2 as R2_
t0 = time.time()
out = {}
R = np.random.default_rng(9)
def rpol(t):
    B = H.E.BASIS[t]
    while True:
        c = R.integers(-2, 3, size=len(B))
        if c.any():
            return sum(ci * np.asarray(v) for ci, v in zip(c, B)).astype(complex)
LT = ['AV', 'AW', 'AsV', 'AsW', 'lamP', 'lamM', 'lamsP', 'lamsM', 'c', 'cs', 'cb', 'cbs']
qp = D.qpoly()
def maxcanon(F, n=60):
    m = 0
    for _ in range(n):
        t1, t2 = LT[R.integers(0, 12)], LT[R.integers(0, 12)]
        m = max(m, max(abs(z) for z in D.canon_vec(F, t1, rpol(t1), t2, rpol(t2), R.integers(-2, 3, size=4))))
    return m
b = np.array([1, -1, 2, 1])
eta = R2_.ETA['P1']
out['NEG S(K_b) without s_K Psi: max |canon Q S|'] = maxcanon(D.Qd(DF.S_K(b, sK=False), qp))
out['S(K_b) with s_K Psi: max |canon Q S|'] = maxcanon(D.Qd(DF.S_K(b, sK=True), qp))
out['NEG S(eta) without s0: max |canon Q S|'] = maxcanon(D.Qd(DF.S_eta(eta, with_s0=False), qp))
print(out, round(time.time() - t0, 1), flush=True)
for tag, xi, et in (('xi+,eta+', R1.XI['P1'], R2_.ETA['P1']), ('xi+,eta-', R1.XI['P1'], R2_.ETA['M1'])):
    gS = D.gpoly(lambda mm: XE.W.S2xi(mm, xi), 0)
    X = D.brd(gS, 0, DF.S_eta(et)) + D.Qd(DF.S2_xieta(xi, et), qp).scale(-1)
    tree = {'X': X, 'gens': {'Delta': DF.S_Delta()}}
    for (i, j) in XE.OMB:
        tree['gens']['M%d%d' % (i, j)] = DF.S_M(XE.antis(4, i, j))
    for (i, j) in XE.RBS:
        tree['gens']['R%d%d' % (i, j)] = DF.S_R(XE.antis(6, i, j))
    cfgs = [(t1, rpol(t1), t2, rpol(t2), R1.MOMS[R.integers(0, 6)]) for (t1, t2) in R1.BOS for _ in range(3)]
    coef, res, scale = XE.fit_bracket(tree, cfgs)
    nz = {k: str(v) for k, v in coef.items() if abs(v) > 1e-9}
    out[tag] = {'fit residual': res, 'scale': scale, 'nonzero coefficients': nz, '(xi,eta)': str(complex(np.asarray(xi) @ np.asarray(et)))}
    # negative control: without the cbar cbar vertex
    Xn = D.brd(gS, 0, DF.S_eta(et)) + D.Qd(DF.S2_xieta(xi, et, cbcb=False), qp).scale(-1)
    tree['X'] = Xn
    coefn, resn, _ = XE.fit_bracket(tree, cfgs)
    out[tag]['NEG without cbar cbar vertex: fit residual'] = resn
    print(tag, out[tag], round(time.time() - t0, 1), flush=True)
json.dump(out, open('../out.nosync/w2/t_w2mme2.json', 'w'), indent=1, default=str)
