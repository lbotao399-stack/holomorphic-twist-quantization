#!/usr/bin/env python3
"""Open-colour order-g^4 analysis of s_1(frak f_A frak f_B) = -1/4 s_1(fhat_A fhat_B), channel (lambdabar, V, V, V),
c = Phi^dd = 0, off shell (all components), from the stored Stage 36 engine output
stage36/ch3_2_3_5/out/ff4_offshell.json (588 graphs, open colour indices A, B kept; read only).

 (0) census: one-/two-site split by colour connectivity, non-BPS components, poles;
 (1) one-site total vs  -1/4 [s_1(fhat_A) fhat_B + fhat_A s_1(fhat_B)]_{g^4}  with s07:eq:s1f;
 (2) two-site total vs the g^4 part of the nabla-covariant completion of [g^2 two-site kernel + T4ch + Wch];
 (3) residual analysis on (a) the s_0-exact span at g^4 (chain-coloured (V.V) E^{(1)} = 6 T4ch[perm] tensors at g^4),
     (b) the complete space of open-colour lambdabar V V V structures (24 colour combs A-o1-o2-o3-o4-B x 3 spinor
     pairings), exact rational read-off;
 (4) free fit of the two-site total on {T1[c4], T1[c5], Wch[6 perms]} + s_0-exact span;
 (5) exact rational read-off of data and prediction on the canonical 8-dim basis K[k,j] (lib38.K_basis) and of the
     one-site total on [V,lambdabar]_A f^(2)_B, [V,lambdabar]_B f^(2)_A;
 (6) statements modulo im s_0: projections orthogonal to the s_0-exact span;
 (7) robustness: second colour sample (seed 7, 1500 entries).
-> out/g4_open_fit.json"""
import itertools
import json
import sys
import numpy as np
import lib38 as M
L, O = M.L, M.O

FF4 = M.S36 / "out" / "ff4_offshell.json"


def me4(op):
    return O.me(op, M.EXT4)


def main():
    d = M.load_channel(FF4, "g4_LVVV")
    one, two, f1, f2 = M.split_sites(d, M.FREE4, M.family4)
    sp4 = M.Space(M.FREE4, M.SYMS4, nsample=900, seed=38)
    out = {"n_graphs": len(d)}
    # (0) census
    out["n_colour_entries"] = sum(len(e) for e in d.values())
    out["poles_nonzero"] = sum(1 for e in d.values() for v in e.values() if v["pole"] != "0")
    out["nonBPS_norm_one_site"] = M.nonbps_norm(one, M.EXT4, M.FREE4, M.SYMS4)
    out["nonBPS_norm_two_site"] = M.nonbps_norm(two, M.EXT4, M.FREE4, M.SYMS4)
    out["families_one_site"] = sorted(f1)
    out["families_two_site"] = sorted(f2)
    print("census", {k: out[k] for k in ["n_graphs", "n_colour_entries", "poles_nonzero", "nonBPS_norm_one_site",
                                         "nonBPS_norm_two_site"]}, flush=True)

    # (1) one-site
    P1 = me4(M.pred_one_site())
    A = sp4.mat([one, P1])
    y, p = A[:, 0], A[:, 1]
    r, rn, rm = M.lstsq(p[:, None], y)
    out["one_site"] = dict(data_norm=float(np.linalg.norm(y)), pred_norm=float(np.linalg.norm(p)),
                           data_minus_pred_norm=float(np.linalg.norm(y - p)), ratio=M.qs(r[0]), ratio_resid_norm=rn)
    print("one-site", out["one_site"], flush=True)

    # (2) two-site
    parts = {"g2": me4(M.pred_two_site(("g2",))), "T4ch": me4(M.pred_two_site(("T4ch",))),
             "Wch": me4(M.pred_two_site(("Wch",)))}
    A = sp4.mat([two, parts["g2"], parts["T4ch"], parts["Wch"]])
    y = A[:, 0]
    pred = A[:, 1] + A[:, 2] + A[:, 3]
    R2 = y - pred
    out["two_site"] = dict(data_norm=float(np.linalg.norm(y)), pred_norm=float(np.linalg.norm(pred)),
                           part_norms={k: float(np.linalg.norm(A[:, i + 1])) for i, k in enumerate(parts)},
                           data_minus_pred_norm=float(np.linalg.norm(R2)))
    print("two-site", out["two_site"], flush=True)

    # (3a) s_0-exact span: chain-coloured (V.V) E, E covariant -> at g^4 (V.V) E^{(1)}
    exact = [(f"T4ch[{pm}]", me4(M.chain_op("T4", pm))) for pm in M.PERMS]
    # one-site exact structures: (V.V) E^{(1)} with disconnected colours  F_{A..}(V.V) x E_B  etc.
    Ex = sp4.mat([b for _, b in exact])
    keepE = M.independent_columns(Ex)
    out["exact_span_rank"] = len(keepE)
    out["exact_span_basis"] = [exact[k][0] for k in keepE]
    rE, rnE, rmE = M.lstsq(Ex[:, keepE], R2)
    out["two_site_residual_on_exact_span"] = dict(coeffs={exact[k][0]: M.qs(x) for k, x in zip(keepE, rE)},
                                                  resid_norm=rnE, resid_max=rmE)
    print("R2 on exact span:", out["two_site_residual_on_exact_span"], flush=True)

    # (3b) complete space of two-site structures
    full = []
    for order in itertools.permutations(range(4)):
        for pr in M.PAIRINGS:
            full.append((f"comb{''.join(map(str, order))}.{pr}", me4(M.quartic(M.comb(order), pr))))
    Fm = sp4.mat([b for _, b in full])
    out["full_space_rank"] = int(np.linalg.matrix_rank(Fm, tol=1e-8))
    print("full two-site space rank", out["full_space_rank"], flush=True)
    rF, rnF, _ = M.lstsq(Fm, R2)
    out["two_site_residual_in_full_space_resid_norm"] = rnF
    rF, rnF, _ = M.lstsq(Fm, y)
    out["two_site_data_in_full_space_resid_norm"] = rnF
    # exact span + independent complement taken from the comb basis
    allm = np.hstack([Ex[:, keepE], Fm])
    keep = M.independent_columns(allm)
    names = [exact[k][0] for k in keepE] + [n for n, _ in full]
    basis_names = [names[k] for k in keep]
    rC, rnC, rmC = M.lstsq(allm[:, keep], R2)
    out["two_site_residual_exact_plus_complement"] = dict(
        basis=basis_names, coeffs={n: M.qs(x) for n, x in zip(basis_names, rC) if abs(x) > 1e-9},
        resid_norm=rnC, resid_max=rmC)
    print("R2 on exact + complement:", out["two_site_residual_exact_plus_complement"]["coeffs"], rnC, flush=True)

    # (4) free fit of the two-site data on class-type structures + exact span
    cls = [("T1[c4]", me4(M.T1(M.C4))), ("T1[c5]", me4(M.T1(M.C5)))] + \
          [(f"Wch[{pm}]", me4(M.chain_op("W", pm))) for pm in M.PERMS]
    Cm = sp4.mat([b for _, b in cls])
    allc = np.hstack([Cm, Ex[:, keepE]])
    nm = [n for n, _ in cls] + [exact[k][0] for k in keepE]
    kc = M.independent_columns(allc)
    out["class_plus_exact_rank"] = len(kc)
    rc, rnc, rmc = M.lstsq(allc[:, kc], y)
    out["two_site_free_fit"] = dict(basis=[nm[k] for k in kc],
                                    coeffs={nm[k]: M.qs(x) for k, x in zip(kc, rc) if abs(x) > 1e-9},
                                    resid_norm=rnc, resid_max=rmc)
    print("two-site free fit:", out["two_site_free_fit"], flush=True)

    # (5) canonical basis read-off
    Kb = M.K_basis()
    Km = sp4.mat([me4(op) for _, op in Kb])
    out["K_rank"] = int(np.linalg.matrix_rank(Km, tol=1e-8))
    for lab, vec in [("data", y), ("prediction", pred), ("pred_g2_part", A[:, 1]), ("pred_T4ch_part", A[:, 2]),
                     ("pred_Wch_part", A[:, 3])] + [(f"exact_{exact[k][0]}", Ex[:, k]) for k in keepE]:
        rk, rnk, rmk = M.lstsq(Km, vec)
        out[f"K_readoff_{lab}"] = dict(coeffs={n: M.qs(x) for (n, _), x in zip(Kb, rk)}, resid_norm=rnk)
        print("K read-off", lab, out[f"K_readoff_{lab}"], flush=True)
    Wone = [("[V,lb]_A f2_B", me4(M.W(M.C1))), ("[V,lb]_B f2_A", me4(M.W(M.C2c)))]
    Wm = sp4.mat([one] + [b for _, b in Wone])
    rw, rnw, _ = M.lstsq(Wm[:, 1:], Wm[:, 0])
    out["one_site_readoff"] = dict(coeffs={n: M.qs(x) for (n, _), x in zip(Wone, rw)}, resid_norm=rnw)
    print("one-site read-off", out["one_site_readoff"], flush=True)

    # (6) modulo im s_0: remove the s_0-exact span (orthogonal projection)
    Qe, _ = np.linalg.qr(Ex[:, keepE])

    def perp(v):
        return v - M.matvec(Qe, M.matvec(Qe.conj().T, v))
    out["mod_s0"] = {
        "data - pred": float(np.linalg.norm(perp(R2))),
        "data - cov(g2 kernel)  [i.e. without T4ch, Wch]": float(np.linalg.norm(perp(y - A[:, 1]))),
        "data - cov(g2 kernel) - T4ch": float(np.linalg.norm(perp(y - A[:, 1] - A[:, 2]))),
        "data - cov(g2 kernel) - cov(Wch)": float(np.linalg.norm(perp(y - A[:, 1] - A[:, 3]))),
        "Wch^(4) itself": float(np.linalg.norm(perp(A[:, 3]))),
        "T4ch^(4) itself": float(np.linalg.norm(perp(A[:, 2]))),
        "T2,T3 parts of cov(g2)": float(np.linalg.norm(perp(me_vec(sp4, [(M.R(-2, 3), "T2"), (M.R(1, 12), "T3")])))),
        "T1 part of cov(g2)": float(np.linalg.norm(perp(me_vec(sp4, [(M.R(-1, 2), "T1")])))),
        "one-site data (one-site exact span removed)": float(np.linalg.norm(perp_one(sp4, one))),
    }
    print("mod s0 norms", out["mod_s0"], flush=True)
    # is Wch^(4) mod im s_0 a multiple of T1^(4) mod im s_0?  (then the g^4 data alone could not separate them)
    t1 = perp(Cm[:, 0] + Cm[:, 1])
    w4 = perp(A[:, 3])
    rr, rnn, _ = M.lstsq(t1[:, None], w4)
    out["Wch4_vs_T1_4_mod_s0"] = dict(coef=M.qs(rr[0]), resid_norm=rnn)
    print("Wch^(4) on T1^(4) mod s0:", out["Wch4_vs_T1_4_mod_s0"], flush=True)

    # (6b) data = -1/2 (T1[c4]+T1[c5])^(4) + Wpair^(4) + exact remainder: coefficients of the remainder on the exact
    # basis, from the data and from the prediction (T2, T3 parts of the completed g^2 kernel + T4ch)
    t1s = Cm[:, 0] + Cm[:, 1]
    rem_d = y + 0.5 * t1s - A[:, 3]
    rem_p = pred + 0.5 * t1s - A[:, 3]
    for lab, v in [("data", rem_d), ("prediction", rem_p)]:
        rx, rnx, _ = M.lstsq(Ex[:, keepE], v)
        out[f"exact_remainder_{lab}"] = dict(coeffs={exact[k][0]: M.qs(x) for k, x in zip(keepE, rx)},
                                             resid_norm=rnx)
        print("exact remainder", lab, out[f"exact_remainder_{lab}"], flush=True)
    # free fit on (T1sym, Wpair, exact): the four A<->B-symmetric coordinates of the data (chk_sym.py: dim 4)
    S5 = np.hstack([t1s[:, None], A[:, 3][:, None], Ex[:, keepE]])
    r5, rn5, _ = M.lstsq(S5, y)
    out["two_site_coords_T1sym_Wpair_exact"] = dict(
        coeffs=dict(zip(["T1[c4]+T1[c5]", "1/4 (Wch[zyx] - Wch[yzx])"]
                        + [exact[k][0] for k in keepE], [M.qs(x) for x in r5])), resid_norm=rn5)
    print("coords", out["two_site_coords_T1sym_Wpair_exact"], flush=True)

    # (7) second colour sample
    sp7 = M.Space(M.FREE4, M.SYMS4, nsample=1500, seed=7)
    B7 = sp7.mat([one, P1, two, parts["g2"], parts["T4ch"], parts["Wch"]])
    out["seed7_one_site_resid_norm"] = float(np.linalg.norm(B7[:, 0] - B7[:, 1]))
    out["seed7_two_site_resid_norm"] = float(np.linalg.norm(B7[:, 2] - B7[:, 3] - B7[:, 4] - B7[:, 5]))
    out["seed7_norms"] = dict(one=float(np.linalg.norm(B7[:, 0])), two=float(np.linalg.norm(B7[:, 2])))
    print("seed 7:", out["seed7_one_site_resid_norm"], out["seed7_two_site_resid_norm"], out["seed7_norms"], flush=True)
    for k in ["one_site", "two_site"]:
        assert np.isfinite(out[k]["data_minus_pred_norm"])
    json.dump(out, open(M.OUT / "g4_open_fit.json", "w"), indent=1)
    return out


def me_vec(sp4, terms):
    """g^4 part of sum_c c (T[c4] + T[c5]) as a vector"""
    tf = {"T1": M.T1, "T2": M.T2, "T3": M.T3}
    op = M.lin_comb([(c, tf[t](col)) for c, t in terms for col in (M.C4, M.C5)])
    return sp4.mat([me4(op)])[:, 0]


def perp_one(sp4, one):
    """remove the one-site s_0-exact span at g^4: f^(2) E^(1) with disconnected colours (f_A E_B, f_B E_A)"""
    ex1 = [me4(O.pair(O.fN(), O.Elam(), c)) for c in (M.C1, M.C2c)]
    Bm = sp4.mat([one] + ex1)
    Q, _ = np.linalg.qr(Bm[:, 1:])
    v = Bm[:, 0]
    return v - M.matvec(Q, M.matvec(Q.conj().T, v))


if __name__ == "__main__":
    main()
