#!/usr/bin/env python3
"""Stage 38 / deriv_g3: in the g^3 channel (lbar, V, V) the curl-type Wch analogue L3 = (d_+a V_+^a) lbar_b f with chain
colour and the chain-coloured three-letter structures N[ch] = lbar_b f f are the same polynomials (f enters only
linearly here).  Ranks of {L3[perm]}, {N[ch perm]} and their union, off-shell and on-shell, and the explicit relation.
Usage: python3 chk_curl.py <b>  -> out/curl_<b>.json"""
import json, sys
import numpy as np
import lib38 as T, basis38 as BS, ana38 as A, chk_qexact as QX

b = int(sys.argv[1]) if len(sys.argv) > 1 else 0
lor = BS.wch_lorentz(b)
L3 = [(f"Wch'[{p}] L3", A.me(BS.tri_sum(lor[2][1], BS.chain_col(p)), T.EXT3)) for p in BS.PERMS]
NC = [(n, A.me(op, T.EXT3)) for n, op in BS.three_letter(b)[:6]]
out = {}
for tag, tr in [("offshell", lambda c: c)]:   # an off-shell identity implies the on-shell one
    R = QX.compress([tr(c) for _, c in L3 + NC], QX.FREE, QX.SAMPLE, QX.SYMS)
    rk = lambda cols: int(np.linalg.matrix_rank(R[:, cols], tol=1e-8 * np.linalg.norm(R)))
    out[tag] = dict(rank_L3=rk(list(range(6))), rank_Nch=rk(list(range(6, 12))), rank_union=rk(list(range(12))))
    # each L3[perm] in span of N[ch]
    rel = {}
    for i, (n, _) in enumerate(L3):
        x, *_ = np.linalg.lstsq(R[:, 6:12], R[:, i], rcond=None)
        rel[n] = dict(resid=float(np.linalg.norm(R[:, i] - R[:, 6:12] @ x)),
                      coeffs={NC[j][0]: A.qr_(x[j]) for j in range(6) if abs(x[j]) > 1e-9})
    out[tag]["L3_in_span_Nch"] = rel
    print(tag, {k: v for k, v in out[tag].items() if k != "L3_in_span_Nch"}, flush=True)
    for n, v in rel.items():
        print("  ", n, "%.1e" % v["resid"], v["coeffs"])
json.dump(out, open(T.OUT / f"curl_{b}.json", "w"), indent=1)
