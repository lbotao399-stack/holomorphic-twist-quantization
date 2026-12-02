#!/usr/bin/env python3
"""Ch3-2 (3): canonical per-family weights.
 kappa-contracted glueball: g^2 and g^3 families on the independent basis {T1, T2, T3} (at g^3 the four structures
 obey T1 + 2 T2 - T3 + 1/2 T4 = 0, proved in ana_glue/chk_rank), in ARTICLE units (engine / (-C2_ENG/4)).
 open index two-site g^3: families on a maximal independent subset of the 18-element basis of ana_open3_fam.
-> out/tables.json"""
import json, warnings
import numpy as np
import lib36 as L, ops36 as O
import ana_glue as G, ana_open as AO, ana_open3 as A3
warnings.filterwarnings("ignore")
out = {}
scale = -0.25 * G.C2           # engine = scale * article
for ch, ext, free in [("g2_LV", G.ext2, ["C", "D"]), ("g3_LVV", G.ext3, ["C", "D", "E"])]:
    syms = L.syms_for(ext)
    basis = G.mes(ext)[:3]
    tot, fams = G.channel_total(ch, ext)
    tab = {}
    for f, cd in sorted(fams.items()) + [("TOTAL", tot)]:
        r, mx, nr, ny = L.fit(cd, [b for _, b in basis], free, syms)
        tab[f] = dict(T1=str(L.qround(r[0] / scale)), T2=str(L.qround(r[1] / scale)), T3=str(L.qround(r[2] / scale)),
                      resid=mx)
        print(ch, f, tab[f], flush=True)
    out["glue_" + ch] = tab
# open index, two-site g^3
import ana_open3_fam as AF


def independent(basis, free, syms, nsample=600):
    sample = L.colour_sample(len(free), nsample)
    mi = {}
    vs = [L.vectorize(b, free, sample, syms, mi) for _, b in basis]
    ns, nm = len(sample), len(mi)
    cols = []
    for v in vs:
        y = np.zeros(nm * ns, dtype=complex)
        for m, x in v.items():
            y[mi[m] * ns:(mi[m] + 1) * ns] = x
        cols.append(y)
    keep, M = [], None
    for k, y in enumerate(cols):
        M2 = y[:, None] if M is None else np.hstack([M, y[:, None]])
        if np.linalg.matrix_rank(M2, tol=1e-8) == M2.shape[1]:
            keep.append(k); M = M2
    return keep


B2, B1 = AF.bases()
ext3, FREE, SYMS = AF.ext3, AF.FREE, AF.SYMS
keep = independent(B2, FREE, SYMS)
Bk = [B2[k] for k in keep]
out["open_two_site_basis"] = [n for n, _ in Bk]
print("independent open two-site basis:", out["open_two_site_basis"], flush=True)
one, two, fam1, fam2 = A3.split_total()
tab = {}
groups = dict(fam2)
groups["curvature triangle + quartic triangle"] = L.add_cdict(fam2["curvature triangle (f_nl leg)"], fam2["triangle with quartic vertex"])
groups["TOTAL"] = two
for f, cd in sorted(groups.items()):
    r, mx, nr, ny = L.fit(cd, [b for _, b in Bk], FREE, SYMS, nsample=600)
    tab[f] = dict(coeffs={n: str(L.qround(x)) for (n, _), x in zip(Bk, r) if abs(x) > 1e-9}, resid=mx, resid_norm=nr, norm=ny)
    print("open two-site", f, tab[f], flush=True)
out["open_two_site_g3"] = tab
json.dump(out, open(L.OUT / "tables.json", "w"), indent=1)
