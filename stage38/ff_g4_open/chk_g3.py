#!/usr/bin/env python3
"""Sanity check of the Stage 38 machinery on the order-g^3 data (stage36 out/ff_offshell.json, channel g3_LVV):
connectivity split one-/two-site, one-site prediction (s07:eq:s1f), two-site prediction (covariant completion of the
g^2 kernel + T4ch + Wch).  Must reproduce the Stage 36 residuals (~1e-14).  -> out/chk_g3.json"""
import json
import numpy as np
import lib38 as M
L, O = M.L, M.O

if __name__ == "__main__":
    d = M.load_channel(M.S36 / "out" / "ff_offshell.json", "g3_LVV")
    one, two, _, _ = M.split_sites(d, M.FREE3)
    sp3 = M.Space(M.FREE3, M.SYMS3, nsample=600, seed=36)
    res = {}
    for name, data, pred in [("one_site", one, M.pred_one_site()), ("two_site", two, M.pred_two_site())]:
        pm = O.me(pred, M.EXT3)
        A = sp3.mat([data, pm])
        y, p = A[:, 0], A[:, 1]
        res[name] = dict(data_norm=float(np.linalg.norm(y)), pred_norm=float(np.linalg.norm(p)),
                         data_minus_pred_norm=float(np.linalg.norm(y - p)))
        print(name, res[name], flush=True)
    json.dump(res, open(M.OUT / "chk_g3.json", "w"), indent=1)
