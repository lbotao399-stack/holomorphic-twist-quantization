#!/usr/bin/env python3
"""Stage 38 / deriv_g3: fits in the QUOTIENT by the c = Phi^dd = 0 image of s_0 (im Q_lin + X E_lin, chk_qexact.py).
Every vector is replaced by A(P) (lbar_0 -> V_0, antisymmetrized under leg 0 <-> leg 1), which kills im Q exactly; the
E_lin generators are added to every basis.  In this quotient every (e) structure lbar_b f f is zero (chk_qexact).
Fits:  A(R) on {Wch analogues} for the readings d_nat (d_+b distributed over V, lbar, f of Wch), d' (no curl), d_all;
       A(two-site - E-completion) on {lift at g^3 (free coefficient)} + d_all : is the lift coefficient 1 and unique?
Usage: python3 chk_quot.py <0|A|B> <b>  -> out/quot_<pat><b>.json"""
import json, sys, time
import numpy as np
import lib38 as T, basis38 as BS, ana38 as A, ana38_sub as SUB, chk_qexact as QX

L, O = T.L, T.O


def dense(cds):
    return QX.compress(cds, QX.FREE, QX.SAMPLE, QX.SYMS)


def fit(M, ycol, cols, names, nE):
    """least squares of column ycol on cols (E generators always included, not reported); independent columns,
    priority: E generators first, then cols in order"""
    order = list(range(1, 1 + nE)) + cols
    keep = A.independent(M, order)
    y = M[:, ycol]
    r, *_ = np.linalg.lstsq(M[:, keep], y, rcond=None)
    res = y - M[:, keep] @ r
    coeffs = {names[j]: A.qr_(x) for j, x in zip(keep, r) if j > nE and abs(x) > 1e-9}
    return dict(resid_norm=float(np.linalg.norm(res)), target_norm=float(np.linalg.norm(y)),
                rank_without_E=len([j for j in keep if j > nE]), coeffs=coeffs)


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    t0 = time.time()
    out = {}
    if pat == "0":
        g2, g3 = A.files("0", 0)
        tot3, one3, two3 = A.load_total(g3)
        Eg = QX.E_space(1)
        # E-completion with the g^2 coefficients (stage36: -2/3 T2, 1/12 T3 on c4, c5)
        E3 = {}
        for col in (BS.c4, BS.c5):
            E3 = L.add_cdict(E3, A.me(O.pair(BS.f(), BS.E(), col), T.EXT3), -2 / 3)
            E3 = L.add_cdict(E3, A.me(BS.epair(lambda a: O.Vp(a), lambda c: BS.nab(BS.E(), c), col), T.EXT3), 1 / 12)
        lift3 = A.me(BS.lift0(), T.EXT3)
        R = L.add_cdict(L.add_cdict(two3, lift3, -1), E3, -1)
        W = [(f"Wch[{p}]", A.me(BS.wch0(p), T.EXT3)) for p in BS.PERMS]
        cds = [R, L.add_cdict(two3, E3, -1)] + Eg + [lift3] + [c for _, c in W]
        names = ["R", "two-E"] + [f"E{i}" for i in range(len(Eg))] + ["lift_g3"] + [n for n, _ in W]
        M = dense([QX.antisym(c) for c in cds])
        nE = len(Eg)
        # shift: column 0 = R, column 1 = two - E; E gens at 2 .. 1 + nE -> rebuild order for fit()
        M2 = np.hstack([M[:, [0]], M[:, 2:2 + nE], M[:, 2 + nE:]])
        nm2 = ["R"] + names[2:2 + nE] + names[2 + nE:]
        lift_idx = 1 + nE
        out["R_on_Wch"] = fit(M2, 0, list(range(lift_idx + 1, len(nm2))), nm2, nE)
        M3 = np.hstack([M[:, [1]], M[:, 2:]])
        nm3 = ["two-E"] + names[2:]
        out["twoE_on_lift_Wch"] = fit(M3, 0, list(range(1 + nE, len(nm3))), nm3, nE)
    else:
        Ron, syms3, lift3, Ecomp, two3 = SUB.remainder(pat, b)
        R = L.add_cdict(L.add_cdict(two3, lift3, -1), Ecomp, -1)
        Eg = QX.E_space(2)
        lor = BS.wch_lorentz(b)
        sets = {}
        for k, (ln, fn) in enumerate(lor):
            for p in BS.PERMS:
                sets.setdefault(k, []).append((f"Wch'[{p}] {ln}", A.me(BS.tri_sum(fn, BS.chain_col(p)), T.EXT3)))
        dsym = [(f"Wch'[{p}] L1+L2", A.me(O.add(BS.tri_sum(lor[0][1], BS.chain_col(p)), BS.tri_sum(lor[1][1], BS.chain_col(p))), T.EXT3)) for p in BS.PERMS]
        allW = [x for k in range(9) for x in sets[k]]
        cds = [R] + Eg + [L.add_cdict(two3, Ecomp, -1), lift3] + [c for _, c in allW] + [c for _, c in dsym]
        names = ["R"] + [f"E{i}" for i in range(len(Eg))] + ["two-E", "lift_g3"] + [n for n, _ in allW] + [n for n, _ in dsym]
        print("vectorizing", len(cds), round(time.time() - t0, 1), flush=True)
        M = dense([QX.antisym(c) for c in cds])
        nE = len(Eg)
        base = 1 + nE + 2
        idx = {n: i for i, n in enumerate(names)}
        def cols_of(ks):
            return [base + 6 * k + j for k in ks for j in range(6)]
        dsym_cols = [idx[n] for n, _ in dsym]
        readings = {"d_nat (L1,L4,L7)": cols_of([0, 3, 6]),
                    "d' (L1+L2,L4..L9)": dsym_cols + cols_of([3, 4, 5, 6, 7, 8]),
                    "d_all (L1..L9)": cols_of(range(9))}
        for rn, cols in readings.items():
            out["R_on " + rn] = fit(M, 0, cols, names, nE)
            print("A(R) on", rn, {k: v for k, v in out["R_on " + rn].items() if k != "coeffs"}, flush=True)
        # lift coefficient in the quotient, next to every Wch analogue
        M3 = np.hstack([M[:, [1 + nE]], M[:, 1:1 + nE], M[:, base - 1:]])
        nm3 = ["two-E"] + names[1:1 + nE] + names[base - 1:]
        out["twoE_on_lift_dall"] = fit(M3, 0, list(range(1 + nE, len(nm3))), nm3, nE)
        print("lift coefficient (quotient, with d_all):", out["twoE_on_lift_dall"]["coeffs"].get("lift_g3"),
              out["twoE_on_lift_dall"]["resid_norm"], flush=True)
        r_d = A.independent(M, list(range(1, 1 + nE)) + cols_of(range(9)))
        r_dl = A.independent(M, list(range(1, 1 + nE)) + cols_of(range(9)) + [1 + nE + 1])
        out["lift_independent_of_dall_mod_exact"] = len(r_dl) > len(r_d)
        out["rank_dall_mod_exact"] = len(r_d) - len(A.independent(M, list(range(1, 1 + nE))))
    out["seconds"] = round(time.time() - t0, 1)
    print(json.dumps({k: v for k, v in out.items()}, indent=0)[:3000])
    json.dump(out, open(T.OUT / f"quot_{pat}{b}.json", "w"), indent=1)
