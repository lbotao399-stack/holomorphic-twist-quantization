"""Lane W2 session 2, item (d): the weight-3 Konishi entry in the rebuild engine (frame Psi).

Input: Omega'_T := Lambda_0(xi') O_T = sum_IJ T_IJ [(A_I, lam_{rho(e_J) xi'}) + (A_J, lam_{rho(e_I) xi'})]   (word form, weight 5/2),
       T = 1 (Konishi K) and T = diag(1,-1,0,0,0,0) (20'), xi' in S_+ (x) W.
Component: Q_1(xi_0) Omega'_T = sum_{pairs} Upsilon_{xi_0}(X_a, X_b) - {F_1^(1)(xi_0), Omega'_T}, xi_0 in S_+ (x) W, xi_0 != xi'.
Outputs at weight 3 on the two-fermion words (lam, lam) (both output chiralities), fitted on
    B_V   = sum_{mu in V}  Gamma(xi_0, lam)_mu Gamma(xi', lam)_mu        (W1's structure, two letters),
    B_perp= sum_{I in perp} Gamma(xi_0, lam)_I Gamma(xi', lam)_I         (the lam lam part of the classical image for T = 1),
    C_T   = sum_IJ T_IJ Gamma(xi_0, lam)_I Gamma(xi', lam)_J (symmetrised; = B_perp for T = 1)
(word values on ordered output legs (lam u1, lam u2): f(u1,u2) - f(u2,u1), the Grassmann order of the engine's words).
One-body: -{F_1^(1)(xi_0), A_perp} = -c_xi Lambda_0(xi_0) A_perp gives -c_xi C_T (pure classical image); the one-body term on the
lam letter produces no (lam, lam) word.  The coefficient of B_V is the candidate class (C_T is the coboundary direction)."""
import os, json, time
import numpy as np
import sympy as sp
import hk2 as H
import hk2_ops as HO
import hk2_konishi as HK
C, K, F, T = HO.C, HO.K, HO.F, HO.T
S1 = HO.S1
SB = [np.asarray(m) for m in S1.SB]
OUTW = os.path.join(H.OUTD, 'w2')


def gam(x, u):
    return np.array([complex(np.asarray(x) @ SB[M] @ np.asarray(u)) for M in range(10)])


def structs(xi0, xip, Tm, u1, u2):
    g01, g02 = gam(xi0, u1), gam(xi0, u2)
    gp1, gp2 = gam(xip, u1), gam(xip, u2)
    def word(fa, fb):                       # Grassmann word value: f(u1,u2) - f(u2,u1)
        return fa - fb
    BV = word(sum(g01[m] * gp2[m] for m in range(4)), sum(g02[m] * gp1[m] for m in range(4)))
    BP = word(sum(g01[4 + I] * gp2[4 + I] for I in range(6)), sum(g02[4 + I] * gp1[4 + I] for I in range(6)))
    CT = word(sum(Tm[I, J] * g01[4 + I] * gp2[4 + J] for I in range(6) for J in range(6)),
              sum(Tm[I, J] * g02[4 + I] * gp1[4 + J] for I in range(6) for J in range(6)))
    return {'B_V': BV, 'B_perp': BP, 'C_T': CT}


def run(log=print, nsamp=6, seed=313):
    HO.setup()
    t0 = time.time()
    xi0 = T.XI_P
    xip = H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
    R = np.random.default_rng(seed)
    q1, q2 = np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])
    Ts = {'K': np.eye(6, dtype=complex), '20prime': np.diag([1, -1, 0, 0, 0, 0]).astype(complex)}
    out = {}
    for tn, Tm in Ts.items():
        words = []
        for I in range(6):
            for J in range(6):
                if Tm[I, J] == 0:
                    continue
                words.append((Tm[I, J], HK.e6(I), HK.rho_xi(HK.e6(J), xip)))
                words.append((Tm[I, J], HK.e6(J), HK.rho_xi(HK.e6(I), xip)))
        res = {}
        for (o1, o2) in (('lamP', 'lamP'), ('lamP', 'lamM'), ('lamM', 'lamP'), ('lamM', 'lamM')):
            rows = []
            for k in range(nsamp):
                B1 = H.E.BASIS[o1]; B2 = H.E.BASIS[o2]
                u1 = sum(c * np.asarray(v) for c, v in zip(R.integers(-2, 3, len(B1)), B1)).astype(complex)
                u2 = sum(c * np.asarray(v) for c, v in zip(R.integers(-2, 3, len(B2)), B2)).astype(complex)
                legs = [(o1, u1, q1), (o2, u2, q2)]
                acc = C.vzero()
                for coef, wa, zb in words:
                    for (Xa, Xb, sg) in ((('AW', wa, None), ('lamP', zb, None), 1),):
                        v = K.ups(('xi', xi0), Xa, Xb, legs)['fin']
                        acc = C.vadd(acc, C.vscale(v, C.g(coef * sg)))
                rows.append((F.symv(acc), structs(xi0, xip, Tm, u1, u2)))
            names = ['B_V', 'B_perp', 'C_T'] if tn != 'K' else ['B_V', 'C_T']
            cs = sp.symbols('c0:%d' % len(names))
            eqs = []
            allzero = all(sp.simplify(v) == 0 for v, _ in rows)
            for v, st in rows:
                eqs.append(sp.expand(v - sum(cs[i] * F.symc(st[nm]) for i, nm in enumerate(names))))
            sol = sp.solve(eqs, cs, dict=True)
            res['%s,%s' % (o1, o2)] = {'all outputs zero': allzero,
                                       'fit': ({nm: str(sp.nsimplify(sol[0].get(cs[i], cs[i]))) for i, nm in enumerate(names)} if sol else 'outside span'),
                                       'structures zero on this chirality': {nm: all(abs(st[nm]) < 1e-12 for _, st in rows) for nm in names}}
            log('   %s %s,%s: %s (%.0f s)' % (tn, o1, o2, res['%s,%s' % (o1, o2)]['fit'], time.time() - t0))
        out[tn] = res
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'O_konishi3.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
