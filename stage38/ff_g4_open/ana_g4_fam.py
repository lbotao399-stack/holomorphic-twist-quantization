#!/usr/bin/env python3
"""Per-family decomposition of the open-colour order-g^4 graphs of s_1(frak f_A frak f_B), channel (lambdabar,V,V,V).
Families (lib38.family4): pentagons (4 cubic vertices; split by the number of gaugino-gluon vertices), boxes with a
quartic vertex (both letters linear), curvature boxes (3 cubic vertices, one letter's f_nl), quartic-vertex triangles
with a curvature leg, and the one-site hat-gluon triangles (E_f nl on one letter, f_nl spectator on the other).
For each two-site family / grouping: norm, exact rational coefficients on the complete 8-dim basis K[k,j], and the
residual norm after a free fit on the 7-dim "covariant span" {T1[c4], T1[c5]} + Wch[6 perms] + s_0-exact span
(the g^4 analogue of the 13-dim span of ana_open3_fam.py), and on the 5-dim span
{T1[c4]+T1[c5], Wch[zyx]-Wch[yzx], s_0-exact (3)} of the prediction's own structures.
-> out/g4_families.json"""
import json
import numpy as np
import lib38 as M
L, O = M.L, M.O
FF4 = M.S36 / "out" / "ff4_offshell.json"


def me4(op):
    return O.me(op, M.EXT4)


def main():
    d = M.load_channel(FF4, "g4_LVVV")
    one, two, f1, f2 = M.split_sites(d, M.FREE4, M.family4)
    nlab = {}
    for lab in d:
        nlab[M.family4(lab)] = nlab.get(M.family4(lab), 0) + 1
    sp4 = M.Space(M.FREE4, M.SYMS4, nsample=900, seed=38)
    Kb = M.K_basis()
    Km = sp4.mat([me4(op) for _, op in Kb])
    exact = [me4(M.chain_op("T4", pm)) for pm in M.PERMS]
    cls = [me4(M.T1(M.C4)), me4(M.T1(M.C5))] + [me4(M.chain_op("W", pm)) for pm in M.PERMS]
    S7 = sp4.mat(cls + exact)
    S7 = S7[:, M.independent_columns(S7)]
    t1s = me4(M.lin_comb([(1, M.T1(M.C4)), (1, M.T1(M.C5))]))
    wpr = me4(M.lin_comb([(1, M.chain_op("W", "zyx")), (-1, M.chain_op("W", "yzx"))]))
    S5 = sp4.mat([t1s, wpr] + exact)
    keep5 = M.independent_columns(S5)
    S5 = S5[:, keep5]
    out = {"rank_cov_span": int(S7.shape[1]), "rank_pred_span": int(S5.shape[1]), "n_graph_labels": nlab,
           "two_site": {}, "one_site": {}}
    print("ranks", out["rank_cov_span"], out["rank_pred_span"], nlab, flush=True)

    def analyse(cd):
        y = sp4.mat([cd])[:, 0]
        rk, rnk, _ = M.lstsq(Km, y)
        r7, rn7, _ = M.lstsq(S7, y)
        r5, rn5, _ = M.lstsq(S5, y)
        c5 = [M.qs(x) for x in r5[:2]]
        return dict(norm=float(np.linalg.norm(y)),
                    nonBPS_norm=M.nonbps_norm(cd, M.EXT4, M.FREE4, M.SYMS4),
                    K_coeffs={n: M.qs(x) for (n, _), x in zip(Kb, rk)}, K_resid_norm=rnk,
                    resid_norm_cov_span7=rn7, resid_norm_pred_span5=rn5,
                    pred_span5_T1sym_Wpair=c5 if rn5 < 1e-10 else None)

    groups = dict(f2)
    pent = {}
    for f, cd in f2.items():
        if f.startswith("pentagon"):
            pent = L.add_cdict(pent, cd)
    groups["ALL pentagons"] = pent
    rest = {}
    for f, cd in f2.items():
        if not f.startswith("pentagon"):
            rest = L.add_cdict(rest, cd)
    groups["ALL non-pentagon (quartic boxes + curvature boxes + quartic curvature triangles)"] = rest
    cq = L.add_cdict(f2.get("curvature box (f_nl leg)", {}), f2.get("quartic-vertex triangle with curvature leg", {}))
    groups["curvature boxes + quartic curvature triangles"] = cq
    qb = L.add_cdict(f2.get("box with quartic vertex", {}), f2.get("quartic-vertex triangle with curvature leg", {}))
    groups["quartic boxes + quartic curvature triangles"] = qb
    groups["TOTAL two-site"] = two
    for f in sorted(groups):
        out["two_site"][f] = analyse(groups[f])
        r = out["two_site"][f]
        print(f, "| norm", round(r["norm"], 6), "| K", r["K_coeffs"], "| Kres", f"{r['K_resid_norm']:.1e}",
              "| res7", f"{r['resid_norm_cov_span7']:.2e}", "| res5", f"{r['resid_norm_pred_span5']:.2e}",
              r["pred_span5_T1sym_Wpair"], flush=True)
    # one-site: only the hat-gluon triangles
    Wone = sp4.mat([me4(M.W(M.C1)), me4(M.W(M.C2c))])
    for f, cd in sorted(f1.items()):
        y = sp4.mat([cd])[:, 0]
        r, rn, _ = M.lstsq(Wone, y)
        out["one_site"][f] = dict(norm=float(np.linalg.norm(y)), coeffs_VlbA_f2B_VlbB_f2A=[M.qs(x) for x in r],
                                  resid_norm=rn)
        print("one-site", f, out["one_site"][f], flush=True)
    json.dump(out, open(M.OUT / "g4_families.json", "w"), indent=1)


if __name__ == "__main__":
    main()
