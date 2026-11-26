"""gate: the profile evaluator at k = 1 reproduces the heat-kernel simplex weights exactly (defect cycles of pairs along Delta, xi, eta, K)"""
import time, json, numpy as np
import hk2 as H
H.activate('new')
import hk2_ops as HO
import w2prof as WP
C, K, F, T = HO.C, HO.K, HO.F, HO.T
HO.setup()
q1, q2 = np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])
def u6(i):
    v = np.zeros(6, complex); v[i] = 1; return v
cases = [(('D0',), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(0), q1), ('AW', u6(1), q2)]),
         (('D0',), ('AW', u6(0), None), ('AW', u6(0), None), [('AW', u6(1), q1), ('AW', u6(1), q2)]),
         (('xi', T.XI_P), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(0), q1), ('lamP', H.E.BASIS['lamP'][0].astype(complex) + 2 * H.E.BASIS['lamP'][3].astype(complex), q2)]),
         (('eta0', T.ETA_P), ('AW', u6(0), None), ('lamP', H.E.BASIS['lamP'][1].astype(complex), None), [('AW', u6(0), q1), ('AW', u6(2), q2)]),
         (('Kfull', np.array([1., -2, 1, 3]), np.array([1., -1, 2, 0])), ('AW', u6(0), None), ('AW', u6(1), None), [('AW', u6(0), q1), ('AW', u6(1), q2)])]
out = []
for gk, Xa, Xb, legs in cases:
    WP.uninstall(); K._GEN_CACHE.clear()
    t0 = time.time(); a = K.ups(gk, Xa, Xb, legs)['fin']; ta = time.time() - t0
    WP.install(1); K._GEN_CACHE.clear()
    t0 = time.time(); b = K.ups(gk, Xa, Xb, legs)['fin']; tb = time.time() - t0
    WP.uninstall()
    out.append({'gen': str(gk[0]), 'heat kernel': C.vstr(a), 'profile k=1': C.vstr(b), 'equal': a == b, 't_hk': round(ta, 2), 't_prof': round(tb, 2)})
    print(out[-1], flush=True)
json.dump(out, open('../out.nosync/w2/t_w2prof.json', 'w'), indent=1)
