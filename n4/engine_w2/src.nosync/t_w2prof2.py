"""gate 2 (log parts): op_fam.q1_bilinears (Q_1 two-body fit a1..a4 on F0, logs) with the heat kernel and with the profile evaluator at k = 1;
then the same fit at k = 2, 3 (item (e))"""
import time, json, sys, numpy as np
import hk2 as H
H.activate('new')
import hk2_ops as HO
import w2prof as WP
C, K, F, T = HO.C, HO.K, HO.F, HO.T
HO.setup()
out = {}
for tag, k in (('heat kernel', None), ('profile k=1', 1), ('profile k=2', 2), ('profile k=3', 3)):
    WP.uninstall(); K._GEN_CACHE.clear()
    if k is not None:
        WP.install(k); K._GEN_CACHE.clear()
    t0 = time.time()
    fits, ok = F.q1_bilinears(T.XI_P, 'P')
    out[tag] = {'fits': {kk: str(v) for kk, v in fits.items()}, 'ok': ok, 's': round(time.time() - t0, 1)}
    print(tag, out[tag], flush=True)
WP.uninstall()
json.dump(out, open('../out.nosync/w2/t_w2prof2.json', 'w'), indent=1)
