#!/usr/bin/env python3
"""Stage 38 / deriv_g3: which Lorentz contractions of the chain-coloured V lbar f (one d_+) structures does the
on-shell two-site remainder R_on need?  For every subset of {L1..L9} (all six chains each), with and without (e),
the residual norm of the fit; minimal sufficient subsets; the unique coefficients on the minimal set; and whether
the g^3 part of the lift is independent of (d_all + e).  Usage: python3 ana38_sub.py <A|B> <b>  -> out/sub_<pat><b>.json"""
import itertools, json, sys, time
import numpy as np
import lib38 as T, basis38 as BS, ana38 as A
L, O = T.L, T.O


def remainder(pat, b):
    g2, g3 = A.files(pat, b)
    syms2 = L.syms_for(T.EXT2) + [A.u0]
    syms3 = L.syms_for(T.EXT3) + [A.u0]
    tot2, one2, two2 = A.load_total(g2)
    tot3, one3, two3 = A.load_total(g3)
    LIFT = BS.lift(pat, b)
    EB = BS.E_terms(b)
    named2 = [("(b) lift", A.me(LIFT, T.EXT2))] + [(n, A.me(op, T.EXT2)) for n, op in EB]
    f2, (M2, y2, keep2, r2) = A.fit_named(two2, named2, A.FREE2, syms2)
    ecoef = {named2[j][0]: complex(x) for j, x in zip(keep2, r2)}
    lift3 = A.me(LIFT, T.EXT3)
    Ecomp = {}
    for n, op in EB:
        Ecomp = L.add_cdict(Ecomp, A.me(op, T.EXT3), ecoef[n])
    R = L.add_cdict(L.add_cdict(two3, lift3, -1), Ecomp, -1)
    return A.onshell(R), syms3, lift3, Ecomp, two3


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    t0 = time.time()
    Ron, syms3, lift3, Ecomp, two3 = remainder(pat, b)
    lor = BS.wch_lorentz(b)
    F = A.Fitter(A.FREE3, syms3)
    y = F.dense([F.vec(Ron)])[:, 0]
    cols, names, ltype = [], [], []
    for k, (ln, fn) in enumerate(lor):
        for perm in BS.PERMS:
            cols.append(F.vec(A.onshell(A.me(BS.tri_sum(fn, BS.chain_col(perm)), T.EXT3))))
            names.append(f"Wch'[{perm}] {ln}")
            ltype.append(k)
    ee = BS.three_letter(b)
    for n, op in ee:
        cols.append(F.vec(A.onshell(A.me(op, T.EXT3))))
        names.append(n)
        ltype.append(9)
    lcol = F.vec(A.onshell(lift3))
    M = F.dense(cols + [lcol])
    y = F.dense([F.vec(Ron)])[:, 0]          # re-densify after all monomials are registered
    ny = np.linalg.norm(y)
    out = dict(target_norm=float(ny), subsets=[])

    def resid(idx):
        keep = A.independent(M, idx)
        if not keep:
            return ny, keep, None
        r, *_ = np.linalg.lstsq(M[:, keep], y, rcond=None)
        return float(np.linalg.norm(y - M[:, keep] @ r)), keep, r
    for with_e in (False, True):
        for k in range(1, 10):
            for S in itertools.combinations(range(9), k):
                idx = [i for i in range(len(names)) if ltype[i] in S or (with_e and ltype[i] == 9)]
                rn, keep, _ = resid(idx)
                if rn < 1e-9 * ny:
                    out["subsets"].append(dict(L=[f"L{s + 1}" for s in S], with_e=with_e, rank=len(keep)))
    # minimal sufficient subsets
    suff = out["subsets"]
    minimal = [s for s in suff if not any(set(t["L"]) < set(s["L"]) and t["with_e"] <= s["with_e"] for t in suff)]
    out["minimal_sufficient"] = minimal
    print("minimal sufficient Lorentz sets:", minimal, flush=True)
    # unique coefficients on each minimal set
    out["minimal_fits"] = []
    for s in minimal:
        S = [int(x[1:]) - 1 for x in s["L"]]
        idx = [i for i in range(len(names)) if ltype[i] in S or (s["with_e"] and ltype[i] == 9)]
        rn, keep, r = resid(idx)
        out["minimal_fits"].append(dict(L=s["L"], with_e=s["with_e"], resid_norm=rn,
                                        coeffs={names[j]: A.qr_(x) for j, x in zip(keep, r) if abs(x) > 1e-9},
                                        dependent=[names[i] for i in idx if i not in keep]))
        print(s["L"], s["with_e"], out["minimal_fits"][-1]["coeffs"], flush=True)
    # is the g^3 part of the lift independent of d_all + e ?
    allidx = list(range(len(names)))
    r_all = len(A.independent(M, allidx))
    r_all_l = len(A.independent(M, allidx + [len(names)]))
    out["rank_dall_e"] = r_all
    out["rank_dall_e_plus_lift3"] = r_all_l
    print("rank d_all+e:", r_all, " with lift_g3:", r_all_l, flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(T.OUT / f"sub_{pat}{b}.json", "w"), indent=1)
    print("done", out["seconds"])
