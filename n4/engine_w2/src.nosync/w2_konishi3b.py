"""Lane W2 session 2, item (d), continued: the ghost and gauge sectors of the two-body Q_1(xi_0) Lambda_0(xi') O_T at weight 3.
The (lam, lam) words vanish identically (w2_konishi3.py, both chiralities, K and 20'); W1 reads the Konishi class in the c sector
(-24 s_c X_V in W1 units).  Degree-0 weight-3 two-letter words with a ghost or a gauge-fixing slot: (c, A^*_perp), (c, A^*_V),
(A_perp, cbar^*), (A_V, cbar^*), (c, cbar) [one derivative], both orders.  Fit of (c, A^*_perp) and (A_perp, cbar^*) on
G^I = Gamma(xi_0, xi')^I (I in perp; Gamma(xi_0,xi')|_V = 0 for equal chirality):  c A^*_I G^I,  A_I cbar^* G^I."""
import os, json, time
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import hk2_konishi as HK
C, K, F, T = HO.C, HO.K, HO.F, HO.T
S1 = HO.S1
SB = [np.asarray(m) for m in S1.SB]
OUTW = os.path.join(H.OUTD, 'w2')


def run(log=print, nsamp=4, seed=919):
    HO.setup()
    t0 = time.time()
    xi0 = T.XI_P
    xip = H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
    G = np.array([complex(xi0 @ SB[M] @ xip) for M in range(10)])
    R = np.random.default_rng(seed)
    moms = [(np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])), (np.array([2, 1, 0, -1]), np.array([-1, 1, 1, 2]))]
    Ts = {'K': np.eye(6, dtype=complex), '20prime': np.diag([1, -1, 0, 0, 0, 0]).astype(complex)}
    out = {'Gamma(xi_0,xi\')|_V': str(np.round(G[:4], 6).tolist()), 'Gamma(xi_0,xi\')|_perp': str(np.round(G[4:], 6).tolist())}
    secs = [('c', 'AsW'), ('AsW', 'c'), ('c', 'AsV'), ('AsV', 'c'), ('AW', 'cbs'), ('cbs', 'AW'), ('AV', 'cbs'), ('cbs', 'AV'),
            ('c', 'cb'), ('cb', 'c')]
    for tn, Tm in Ts.items():
        words = []
        for I in range(6):
            for J in range(6):
                if Tm[I, J] == 0:
                    continue
                words.append((Tm[I, J], HK.e6(I), HK.rho_xi(HK.e6(J), xip)))
                words.append((Tm[I, J], HK.e6(J), HK.rho_xi(HK.e6(I), xip)))
        res = {}
        for (o1, o2) in secs:
            rows = []
            for k in range(nsamp):
                dim = {'AW': 6, 'AsW': 6, 'AV': 4, 'AsV': 4, 'c': 1, 'cs': 1, 'cb': 1, 'cbs': 1}
                def rv(t):
                    while True:
                        x = R.integers(-2, 3, dim[t]).astype(complex)
                        if x.any():
                            return x
                u1, u2 = rv(o1), rv(o2)
                q1, q2 = moms[k % 2]
                legs = [(o1, u1, q1), (o2, u2, q2)]
                acc = C.vzero()
                for coef, wa, zb in words:
                    v = K.ups(('xi', xi0), ('AW', wa, None), ('lamP', zb, None), legs)['fin']
                    acc = C.vadd(acc, C.vscale(v, C.g(coef)))
                # structure G^I on the (scalar, perp) slots: value u_scalar * (G_perp . u_perp)
                def st():
                    if (o1, o2) in (('c', 'AsW'), ('AW', 'cbs')):
                        return complex(u1[0] * 0 + 1) * 0 + complex(np.dot(G[4:], np.asarray(u2)) * (u1[0] if o1 == 'c' else 1)) if o1 == 'c' else complex(np.dot(G[4:], np.asarray(u1)) * u2[0])
                    if (o1, o2) in (('AsW', 'c'), ('cbs', 'AW')):
                        return complex(np.dot(G[4:], np.asarray(u1)) * u2[0]) if o1 == 'AsW' else complex(np.dot(G[4:], np.asarray(u2)) * u1[0])
                    return 0j
                rows.append((F.symv(acc), st()))
            zero = all(sp.simplify(v) == 0 for v, _ in rows)
            ratios = sorted({str(sp.nsimplify(sp.expand(v / F.symc(s)))) for v, s in rows if abs(s) > 1e-12}) if not zero else []
            res['%s,%s' % (o1, o2)] = {'all zero': zero, 'value / G-structure': ratios,
                                       'values': [str(v) for v, _ in rows][:2]}
            log('   %s %s,%s: zero %s ratios %s (%.0f s)' % (tn, o1, o2, zero, ratios, time.time() - t0))
        out[tn] = res
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'O_konishi3b.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
