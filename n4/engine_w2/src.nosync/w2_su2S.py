"""su(2) family, S_1 two-site density: Upsilon_eta(Z, psi) on the ordered output words (A_perp A_perp), Z = iota_w A|_perp (w null),
psi = lam_{rho(w) xi}; compared with the classical image (Z, Lambda_0(eta) psi), Lambda_0(eta) lam_zeta = n_eta sum_J (zeta, rho(e_J) eta) A_J."""
import json, os, numpy as np, sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO, hk2_konishi as HK
C, K, F, T = HO.C, HO.K, HO.F, HO.T
HO.setup()
xi, eta = T.XI_P, T.ETA_P
w = np.array([1, 1j, 0, 0, 0, 0], dtype=complex)
zeta = HK.rho_xi(w, xi)
cl = HK.cl_eta_on_lambda(zeta, eta)                    # Lambda_0(eta) psi = n_eta sum_J cl[J] A_J
q1, q2 = np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])
out = {}
for order in ('Z,psi', 'psi,Z'):
    W = np.zeros((6, 6), dtype=object)
    vals = {}
    for c in range(6):
        for d in range(6):
            legs = [('AW', HK.e6(c), q1), ('AW', HK.e6(d), q2)]
            Xa, Xb = (('AW', w, None), ('lamP', zeta, None)) if order == 'Z,psi' else (('lamP', zeta, None), ('AW', w, None))
            v = K.ups(('eta0', eta), Xa, Xb, legs)['fin']
            vals[(c, d)] = F.symv(v)
    # classical image for the word: (Z, Lambda psi): w_c cl_d  (order Z,psi) ; (Lambda psi, Z): cl_c w_d
    base = {(c, d): (w[c] * cl[d] if order == 'Z,psi' else cl[c] * w[d]) for c in range(6) for d in range(6)}
    ratios = set()
    for k, v in vals.items():
        b = complex(base[k])
        if abs(b) > 1e-12:
            ratios.add(str(sp.nsimplify(sp.expand(v / F.symc(b)))))
        elif sp.simplify(v) != 0:
            ratios.add('nonzero where classical image vanishes')
    out[order] = sorted(ratios)
    print(order, out[order], flush=True)
json.dump(out, open(os.path.join(H.OUTD, 'w2', 'O_su2S.json'), 'w'), indent=1)
