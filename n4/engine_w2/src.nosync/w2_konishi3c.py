"""Lane W2 session 2, item (d): the (A_perp, A_V) sector of the two-body Q_1(xi_0) Lambda_0(xi') O_T at weight 3 (the only nonzero
two-letter outputs: (lam,lam), (c,A^*), (A,cbar^*), (c,cbar), (A_perp,A_perp), (A_V,A_V) all vanish).  Word (A_perp at q1, A_V at q2)
and reverse; fit on the T-structures with G^J = Gamma(xi_0, xi')^J (Lorentz scalar, R vector) and w^{mu nu, J} = Gamma(xi_0, rho_mu rho_nu xi')^J
antisymmetrised (self-dual 2-form, R vector):
   S1 = T_IJ G^J A_I (d.A_V),  S2 = T_IJ G^J (d_mu A_I) A_mu,  S3 = T_IJ w^{mu nu J} A_I d_mu A_nu,  S4 = T_IJ w^{mu nu J} (d_mu A_I) A_nu."""
import os, json, time
import numpy as np, sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO, hk2_konishi as HK
C, K, F, T = HO.C, HO.K, HO.F, HO.T
S1m = HO.S1
SB = [np.asarray(m) for m in S1m.SB]; SS = [np.asarray(m) for m in S1m.SS]
OUTW = os.path.join(H.OUTD, 'w2')
HO.setup()
xi0 = T.XI_P; xip = H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
G = np.array([complex(xi0 @ SB[4 + J] @ xip) for J in range(6)])
Wt = np.zeros((4, 4, 6), complex)
for m in range(4):
    for n in range(4):
        for J in range(6):
            Wt[m, n, J] = 0.5 * (xi0 @ SB[4 + J] @ (SS[m] @ SB[n] - SS[n] @ SB[m]) @ xip)
R = np.random.default_rng(11)
out = {'G': str(np.round(G, 6).tolist())}
t0 = time.time()
for tn, Tm in (('K', np.eye(6, dtype=complex)), ('20prime', np.diag([1, -1, 0, 0, 0, 0]).astype(complex))):
    words = []
    for I in range(6):
        for J in range(6):
            if Tm[I, J] != 0:
                words.append((Tm[I, J], HK.e6(I), HK.rho_xi(HK.e6(J), xip)))
                words.append((Tm[I, J], HK.e6(J), HK.rho_xi(HK.e6(I), xip)))
    TG = Tm @ G; TW = np.einsum('IJ,mnJ->mnI', Tm, Wt)
    for order in ('perp,V', 'V,perp'):
        rows = []
        for k in range(10):
            u = R.integers(-2, 3, 6).astype(complex); a = R.integers(-2, 3, 4).astype(complex)
            qa = R.integers(-2, 3, 4); qb = R.integers(-2, 3, 4)
            if order == 'perp,V':
                legs = [('AW', u, qa), ('AV', a, qb)]; qp, qv = qa, qb
            else:
                legs = [('AV', a, qa), ('AW', u, qb)]; qv, qp = qa, qb
            acc = C.vzero()
            for coef, wa, zb in words:
                acc = C.vadd(acc, C.vscale(K.ups(('xi', xi0), ('AW', wa, None), ('lamP', zb, None), legs)['fin'], C.g(coef)))
            iqv, iqp = 1j * qv, 1j * qp
            st = [ (TG @ u) * (iqv @ a), (TG @ u) * (iqp @ a), np.einsum('mnI,I,m,n->', TW, u, iqv, a), np.einsum('mnI,I,m,n->', TW, u, iqp, a)]
            rows.append((F.symv(acc), [F.symc(x) for x in st]))
        cs = sp.symbols('s1:5')
        eqs = [sp.expand(v - sum(c * s for c, s in zip(cs, st))) for v, st in rows]
        sol = sp.solve(eqs, cs, dict=True)
        out['%s %s' % (tn, order)] = {str(kk): str(sp.nsimplify(vv)) for kk, vv in sol[0].items()} if sol else 'outside span of S1..S4'
        print(tn, order, out['%s %s' % (tn, order)], '%.0f s' % (time.time() - t0), flush=True)
json.dump(out, open(os.path.join(OUTW, 'O_konishi3c.json'), 'w'), indent=1)
