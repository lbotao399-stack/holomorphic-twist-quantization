#!/usr/bin/env python3
"""Ranks of the candidate bases at order g^3 (lambdabar, V, V), on-shell projected, free index b = 0:
(d_all) 9 x 6, (d') 7 x 6, (e) 16, covariant-exact lbar f f directions; and their overlaps.  -> out/basis_ranks.json"""
import json, time
import lib38 as T, basis38 as BS, ana38 as A
L, O = T.L, T.O
t0 = time.time()
syms3 = L.syms_for(T.EXT3) + [A.u0]
b = 0
dp = [(n, A.onshell(O.me(op, T.EXT3))) for n, op in BS.wch_basis(b, "noncurl")]
da = [(n, A.onshell(O.me(op, T.EXT3))) for n, op in BS.wch_basis(b, "all")]
ee = [(n, A.onshell(O.me(op, T.EXT3))) for n, op in BS.three_letter(b)]
qx = [(n, A.onshell(O.me(op, T.EXT3))) for n, op in BS.cov_exact(b)]
print("built", round(time.time() - t0, 1), flush=True)
r = {}
for name, B in [("e", ee), ("d'", dp), ("d_all", da), ("covexact", qx), ("d'+e", dp + ee), ("d_all+e", da + ee),
                ("e+covexact", ee + qx), ("d'+covexact", dp + qx), ("d'+e+covexact", dp + ee + qx), ("d_all+covexact", da + qx), ("d_all+e+covexact", da + ee + qx)]:
    f = A.fit_named({}, B, A.FREE3, syms3)[0]
    r[name] = dict(n=len(B), rank=f["rank"], dependent=f["zero_or_dependent"])
    print(name, len(B), f["rank"], flush=True)
json.dump(r, open(T.OUT / "basis_ranks.json", "w"), indent=1)
print(round(time.time() - t0, 1))
