"""quick probe: bosonic outputs of the two-body Q_1(xi_0) Lambda_0(xi') O_T at weight 3 (A A with one derivative), K and 20'"""
import numpy as np, sympy as sp, json, os
import hk2 as H
H.activate('new')
import hk2_ops as HO, hk2_konishi as HK
C, K, F, T = HO.C, HO.K, HO.F, HO.T
HO.setup()
xi0 = T.XI_P; xip = H.SO.xi_generic('P', coef=(0, 1, 1, -2, 1, 0, 2, -1))
R = np.random.default_rng(5)
out = {}
for tn, Tm in (('K', np.eye(6, dtype=complex)), ('20prime', np.diag([1, -1, 0, 0, 0, 0]).astype(complex))):
    words = []
    for I in range(6):
        for J in range(6):
            if Tm[I, J] != 0:
                words.append((Tm[I, J], HK.e6(I), HK.rho_xi(HK.e6(J), xip)))
                words.append((Tm[I, J], HK.e6(J), HK.rho_xi(HK.e6(I), xip)))
    for (o1, o2, d1, d2) in (('AW', 'AW', 6, 6), ('AW', 'AV', 6, 4), ('AV', 'AW', 4, 6), ('AV', 'AV', 4, 4)):
        vals = []
        for k in range(2):
            u1 = R.integers(-2, 3, d1).astype(complex); u2 = R.integers(-2, 3, d2).astype(complex)
            q1, q2 = (np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])) if k == 0 else (np.array([2, 1, 0, -1]), np.array([-1, 1, 1, 2]))
            acc = C.vzero()
            for coef, wa, zb in words:
                acc = C.vadd(acc, C.vscale(K.ups(('xi', xi0), ('AW', wa, None), ('lamP', zb, None), [(o1, u1, q1), (o2, u2, q2)])['fin'], C.g(coef)))
            vals.append(str(F.symv(acc)))
        out['%s %s,%s' % (tn, o1, o2)] = vals
        print(tn, o1, o2, vals, flush=True)
json.dump(out, open(os.path.join(H.OUTD, 'w2', 't_w2k3c.json'), 'w'), indent=1)
