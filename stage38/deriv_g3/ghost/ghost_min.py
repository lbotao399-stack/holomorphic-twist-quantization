#!/usr/bin/env python3
"""Stage 38 / deriv_g3 / ghost: explicit representative of the obstruction.
The target y (two-site data - lift - fixed P pairs, all channels) is outside the image of the full redefinition space V3
(E-terms, covariant-exact, Y_3', Z lbar- and c-type).  Find the smallest set of Wch' analogues W (Lorentz type Lk,
6 chains each) with y in im(V3) + span(W); the coefficients of W are unique when W is independent modulo im(V3).
Usage: python3 ghost_min.py <A|B> <b>  -> out/min_<pat><b>.json"""
import itertools, json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
from checked_matvec import matvec
import ghost38 as G   # noqa: E402

T, BS, A, O = G.T, G.BS, G.A, G.O


def extra(pat, b):
    cols = []
    f = O.fN()
    for ln, lorz in G.Zlb_lorentz(b).items():           # delta_1((d c) f) pair term NOT tied to d P - Z (relaxed rule)
        for cn in G.COL4:
            Z = G.two_letter(G.Vletter, G.Lletter, lorz, cn)
            op = G.rot_times("A", Z, "B", f) if pat == "A" else G.rot_times("B", Z, "A", f)
            cols.append((f"W {ln} [{cn}]", "Wsplit", {"g3": A.me(op, G.EXT3), "g3c": A.me(op, G.EXT3c)}))
    lor = BS.wch_lorentz(b)
    for k, (ln, fn) in enumerate(lor):
        for p in BS.PERMS:
            cols.append((f"Wch'[{p}] {ln}", f"L{k + 1}", {"g3": A.me(BS.tri_sum(fn, BS.chain_col(p)), G.EXT3)}))
    return cols


def qr(z):
    return str(T.L.qround(z, den=20000))


def projected_fit(projected, target, original_scale):
    """Use the pre-projection scale even when every new column vanishes."""
    if original_scale <= 0 or not np.isfinite(original_scale):
        raise ArithmeticError("invalid system scale")
    basis, singular, _ = np.linalg.svd(projected, full_matrices=False)
    if not np.isfinite(singular).all():
        raise ArithmeticError("nonfinite singular value")
    cut = 1e-9 * original_scale
    if np.any((singular >= cut / 10) & (singular <= cut * 10)):
        raise ArithmeticError("ambiguous projected rank")
    rank = int((singular > cut).sum())
    if rank == 0:
        return 0, float(np.linalg.norm(target))
    image = basis[:, :rank]
    residue = target - matvec(image, matvec(image.conj().T, target))
    return rank, float(np.linalg.norm(residue))


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    t0 = time.time()
    blocks, names, groups, info = G.build(pat, b, extra)
    G.NAMES_ALL, G.GROUPS_ALL = names, groups
    np.savez_compressed(G.OUT / f"system_min_{pat}{b}.npz", g2=blocks["g2"], g3=blocks["g3"], g3c=blocks["g3c"],
                        names=np.array(names), groups=np.array(groups))
    kP = json.load(open(G.OUT / "ghost_00.json"))["kappa_P"]
    jP = groups.index("P")
    BL = ("g2", "g3", "g3c")
    y = np.concatenate([blocks[k][:, 0] - complex(*kP) * blocks[k][:, 1 + jP] for k in BL])

    def cols(use):
        idx = [i for i, g in enumerate(groups) if g in use]
        return np.vstack([blocks[k][:, [1 + i for i in idx]] for k in BL]), idx
    V3 = ["X1", "X2", "covexact", "Y3", "Zlb", "Zc"]
    GV, _ = cols(V3)
    U, sv, Vh = np.linalg.svd(GV, full_matrices=False)
    Ur = U[:, sv > 1e-9 * sv[0]]
    proj = lambda M: M - Ur @ (Ur.conj().T @ M)
    yp = y - matvec(Ur, matvec(Ur.conj().T, y))
    res = dict(pattern=pat, b=b, rank_V3=int(Ur.shape[1]), obstruction_norm=float(np.linalg.norm(yp)), types={})
    # rank of each Lorentz type modulo the image, and the residual with that type alone
    LT = [f"L{k}" for k in range(1, 10)]
    for g in LT:
        Gg, ig = cols([g])
        Gp = proj(Gg)
        r, distance = projected_fit(Gp, yp, sv[0])
        if r != G.rank(np.hstack([GV, Gg])) - res["rank_V3"]:
            raise ArithmeticError(("augmented rank mismatch", g, r))
        res["types"][g] = dict(rank_mod_image=r, resid=distance)
    print("per type:", res["types"], flush=True)
    # minimal sufficient sets of Lorentz types
    found = []
    for r in range(1, 4):
        for S in itertools.combinations(LT, r):
            if any(set(f) <= set(S) for f in found):
                continue
            Gs, iS = cols(list(S))
            Gp = proj(Gs)
            _, distance = projected_fit(Gp, yp, sv[0])
            if distance < 1e-8 * res["obstruction_norm"]:
                found.append(S)
        if found:
            break
    res["minimal_sets"] = [list(S) for S in found]
    # unique representatives: greedy independent columns mod image within each minimal set, then exact coefficients
    reps = {}
    for S in found:
        Gs, iS = cols(list(S))
        Gp = proj(Gs)
        keep = []
        for j in range(Gp.shape[1]):
            if G.rank(np.hstack([GV, Gs[:, keep + [j]]])) == res["rank_V3"] + len(keep) + 1:
                keep.append(j)
        x, *_ = np.linalg.lstsq(Gp[:, keep], yp, rcond=None)
        rr = float(np.linalg.norm(yp - matvec(Gp[:, keep], x)))
        reps["+".join(S)] = dict(resid=rr, n_independent=len(keep),
                                 coeffs={names[iS[j]]: qr(v) for j, v in zip(keep, x) if abs(v) > 1e-9})
        print("rep", S, rr, reps["+".join(S)]["coeffs"], flush=True)
    res["representatives"] = reps
    # the rest is removable: target minus the representative, by which parts of the redefinition space?
    S = found[0]
    Gs, iS = cols(list(S))
    keep_names = reps["+".join(S)]["coeffs"]
    rep_vec = np.zeros_like(y)
    for j, i in enumerate(iS):
        if names[i] in keep_names:
            from sympy import sympify
            rep_vec = rep_vec + complex(sympify(keep_names[names[i]])) * Gs[:, j]
    y2 = y - rep_vec
    res["removable_part"] = {}
    for vn, use in {"no Z, no Y3 (E, covexact only)": ["X1", "X2", "covexact"],
                    "no Z (E, covexact, Y3)": ["X1", "X2", "covexact", "Y3"],
                    "natural Z only (E, covexact, Znat), no Y3": ["X1", "X2", "covexact", "Znat"],
                    "natural Z + Y3": ["X1", "X2", "covexact", "Y3", "Znat"],
                    "lbar-type Z + Y3": ["X1", "X2", "covexact", "Y3", "Zlb"],
                    "lbar-type Z, no Y3": ["X1", "X2", "covexact", "Zlb"],
                    "full V3": V3,
                    "V3 + relaxed (d c) f pair": V3 + ["Wsplit"]}.items():
        Gu, iu = cols(use)
        x, *_ = np.linalg.lstsq(Gu, y2, rcond=None)
        r = y2 - matvec(Gu, x)
        nb = [blocks[k].shape[0] for k in BL]
        out = {"resid_" + k: float(np.linalg.norm(r[sum(nb[:i]):sum(nb[:i + 1])])) for i, k in enumerate(BL)}
        out["resid_total"] = float(np.linalg.norm(r))
        out["coef_Znat"] = {names[i]: G.A.qr_(v) for i, v in zip(iu, x) if groups[i] == "Znat"}
        res["removable_part"][vn] = out
        print("removable part,", vn, out, flush=True)
    # a particular delta_1(c d f) (lbar-type Z) for the removable part: E-terms and covariant-exact first, then Z
    use = ["X1", "X2", "covexact", "Zlb"]
    Gu, iu = cols(use)
    keep = G.A.independent(Gu, list(range(Gu.shape[1])))
    x, *_ = np.linalg.lstsq(Gu[:, keep], y2, rcond=None)
    res["particular_Z"] = {names[iu[j]]: qr(v) for j, v in zip(keep, x) if groups[iu[j]] == "Zlb" and abs(v) > 1e-9}
    res["particular_covexact"] = {names[iu[j]]: qr(v) for j, v in zip(keep, x) if groups[iu[j]] == "covexact" and abs(v) > 1e-9}
    res["particular_resid"] = float(np.linalg.norm(y2 - matvec(Gu[:, keep], x)))
    res["n_Z_independent_of_E_cov"] = sum(1 for j in keep if groups[iu[j]] == "Zlb")
    print("particular Z:", res["particular_Z"], "cov:", res["particular_covexact"], "resid", res["particular_resid"], flush=True)
    # relaxed rule: does it remove the obstruction itself?
    Gu, iu = cols(V3 + ["Wsplit"])
    x, *_ = np.linalg.lstsq(Gu, y, rcond=None)
    res["obstruction_with_relaxed_rule"] = float(np.linalg.norm(y - matvec(Gu, x)))
    res["rank_V3_plus_Wsplit"] = G.rank(Gu)
    res["rank_V3_plus_Wsplit_plus_y"] = G.rank(np.hstack([Gu, y[:, None]]))
    print("relaxed rule: resid", res["obstruction_with_relaxed_rule"], res["rank_V3_plus_Wsplit"], res["rank_V3_plus_Wsplit_plus_y"], flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(res, open(G.OUT / f"min_{pat}{b}.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "representatives"}, indent=1))
