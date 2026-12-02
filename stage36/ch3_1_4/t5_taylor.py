"""Check 5 (Ch3-1 item 3): pattern-by-pattern comparison of every derivative pattern (m1, m2) of total order <= N
(dense Taylor arrays in theta_1, theta_2 at random complex holomorphic momenta, seeds 1 and 2), independent of the
cell-density method of majcompare.py, plus an explicit table of the (m1, m2) <= (2, 2) Taylor coefficients of the
Konishi pair phibar psihat and of psihat fhat (DR summed over all graphs vs eq:all-16-general).
Usage: python3 t5_taylor.py VARIANT N"""
import json, sys
import numpy as np
import majmodel as MJ  # noqa
import ntaylor as NT
import majcompare as MC
NT.HERE = MC.HERE
variant, N = sys.argv[1], int(sys.argv[2])
FAMS = NT.fams("P")
out = {}
for name in [n for n in FAMS if "lb" not in n]:
    X, Y, chans = FAMS[name]
    res, one = NT.compare(variant, X, Y, NT.with_ghost_channels(chans), ["P"], N)
    ok = all(v["equal"] for v in res.values())
    out[name] = dict(all_equal=ok, networks=len(res), max_patterns=max([v["npat"] for v in res.values()] + [0]),
                     maxdiff=max([v["maxdiff"] for v in res.values()] + [0.0]),
                     max_value=max([max(v["DR"], v["HK"]) for v in res.values()] + [0.0]))
    print(f"{variant} {name:14s} every pattern of total order <= {N}: equal {ok}  ({len(res)} network x letter entries,"
          f" max |diff| {out[name]['maxdiff']:.1e}, max value {out[name]['max_value']:.2e})", flush=True)
# explicit low patterns
expl = {}
for name in ("phib:P Psi:P", "Psi:P f"):
    X, Y, chans = FAMS[name]
    chans = NT.with_ghost_channels(chans)
    rng = np.random.default_rng(1)
    mom = [complex(*rng.normal(size=2)) for _ in range(4)]
    dr, _ = NT.dr_side(variant, X, Y, chans, N, mom)
    hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
    hk = NT.hk_side(X, Y, hk_chans, ["P"], N, mom)
    tab = {}
    for bk in set(dr) | set(hk):
        for lk in set(dr.get(bk, {})) | set(hk.get(bk, {})):
            a = np.asarray(dr.get(bk, {}).get(lk, 0)); b = np.asarray(hk.get(bk, {}).get(lk, 0))
            arr = a if a.ndim == 4 else b
            if arr.ndim != 4:
                continue
            for idx in np.ndindex(*arr.shape):
                m1, m2 = idx[0] + idx[1], idx[2] + idx[3]
                if m1 > 2 or m2 > 2:
                    continue
                va = complex(a[idx]) if a.ndim == 4 else 0j
                vb = complex(b[idx]) if b.ndim == 4 else 0j
                if abs(va) < 1e-12 and abs(vb) < 1e-12:
                    continue
                tab[f"{bk} | {lk} | theta1^{idx[:2]} theta2^{idx[2:]}"] = [round(va.real, 10), round(va.imag, 10),
                                                                            round(vb.real, 10), round(vb.imag, 10)]
    expl[name] = tab
    print(name, "explicit (m1,m2)<=(2,2) Taylor coefficients [DR re, im, HK re, im]:", len(tab), "entries; max |DR-HK| =",
          max(abs(complex(v[0], v[1]) - complex(v[2], v[3])) for v in tab.values()), flush=True)
json.dump(dict(summary=out, explicit=expl, momenta_seed=1), open(f"out/t5_taylor_{variant}_N{N}.json", "w"), indent=1)
