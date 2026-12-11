#!/usr/bin/env python3
"""Stage 38 / deriv_g3 / ghost: localize and represent the obstruction found by ghost38.py.
Extra (diagnostic) columns, lambdabar g^3 block only: (e) lbar_b f f (16), Wch' analogues L1..L9 x 6 chains (54);
untied E-terms (X1 at g^2 and at g^3 separately).  Fits:
  F1  full redefinition space (V3: E, covexact, Y3, Zlb, Zc; P fixed) without the ghost block   -> lambdabar-only
  F2  V3 with X1 untied between g^2 and g^3                                                     -> role of the E tie
  F3  V3 + (e)                                                                                  -> obstruction in (e)?
  F4  V3 + d_all                                                                                -> obstruction in Wch'?
  F5  V3 + (e) + d_all
Ranks: how many (e) / d_all directions lie outside the image of V3.
Usage: python3 ghost_obs.py <A|B> <b>  -> out/obs_<pat><b>.json"""
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ghost38 as G   # noqa: E402
UNTIE = False

T, BS, A, CJ, O = G.T, G.BS, G.A, G.CJ, G.O


def extra(pat, b):
    cols = []
    for n, op in BS.three_letter(b):
        cols.append(("(e) " + n, "e", {"g3": A.me(op, G.EXT3)}))
    lor = BS.wch_lorentz(b)
    for k, (ln, fn) in enumerate(lor):
        for p in BS.PERMS:
            cols.append((f"Wch'[{p}] {ln}", "dall", {"g3": A.me(BS.tri_sum(fn, BS.chain_col(p)), G.EXT3)}))
    if UNTIE:
        for n, op in CJ.X1_generators(2):
            cols.append((n + " @g2", "X1g2", {"g2": A.me(op, G.EXT2)}))
            cols.append((n + " @g3", "X1g3", {"g3": A.me(op, G.EXT3)}))
    return cols


def qr(z):
    return str(T.L.qround(z, den=20000))


if __name__ == "__main__":
    pat, b = sys.argv[1], int(sys.argv[2])
    UNTIE = len(sys.argv) > 3 and sys.argv[3] == "untie"
    t0 = time.time()
    blocks, names, groups, info = G.build(pat, b, extra)
    G.NAMES_ALL, G.GROUPS_ALL = names, groups
    kP = json.load(open(G.OUT / "ghost_00.json"))["kappa_P"]
    fixed = {groups.index("P"): complex(kP[0], kP[1])}
    V3 = ["X1", "X2", "covexact", "Y3", "Zlb", "Zc"]
    V3u = ["X1g2", "X1g3", "X2", "covexact", "Y3", "Zlb", "Zc"]
    res = dict(pattern=pat, b=b, fits={})
    fits = {
        "V3 (all channels)": (V3, ("g2", "g3", "g3c")),
        "F1 V3, lambdabar channels only": (V3, ("g2", "g3")),
        "F1' V3, g3 lambdabar only": (V3, ("g3",)),

        "F3 V3 + (e)": (V3 + ["e"], ("g2", "g3", "g3c")),
        "F4 V3 + d_all": (V3 + ["dall"], ("g2", "g3", "g3c")),
        "F5 V3 + (e) + d_all": (V3 + ["e", "dall"], ("g2", "g3", "g3c")),
    }
    if UNTIE:
        fits = {"F2 V3 with X1 untied": (V3u, ("g2", "g3", "g3c")), "F6 V3 untied + (e)": (V3u + ["e"], ("g2", "g3", "g3c")),
                "F2' V3 untied, lambdabar only": (V3u, ("g2", "g3"))}
    sols = {}
    for fn, (use, blks) in fits.items():
        r, idx, x = G.solve(blocks, groups, use, fixed, blks)
        res["fits"][fn] = r
        sols[fn] = (idx, x)
        print(fn, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items() if k != "coef_small_groups"}, flush=True)
    # (e) and d_all directions outside the image of V3 (all channels)
    def stack(use, blks=("g2", "g3", "g3c")):
        idx = [i for i, g in enumerate(groups) if g in use]
        return np.vstack([blocks[k][:, [1 + i for i in idx]] for k in blks]), idx
    GV3, _ = stack(V3)
    Ge, ie = stack(["e"])
    Gd, id_ = stack(["dall"])
    r0 = G.rank(GV3)
    res["rank_V3"] = r0
    res["rank_V3_plus_e"] = G.rank(np.hstack([GV3, Ge]))
    res["rank_V3_plus_dall"] = G.rank(np.hstack([GV3, Gd]))
    res["rank_e"] = G.rank(Ge)
    # the (e) directions outside im(V3) number rank_V3_plus_e - rank_V3; F3 shows the obstruction is not among them.
    # (a greedy projection read-off of (e) coefficients used here before was numerically meaningless and is removed;
    #  the exact representative of the obstruction is computed by ghost_min.py / verdict.py)
    res["e_directions_outside_image"] = res["rank_V3_plus_e"] - r0
    res["dall_directions_outside_image"] = res["rank_V3_plus_dall"] - r0
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps({k: v for k, v in res.items() if k != "fits"}, indent=1), flush=True)
    json.dump(res, open(G.OUT / f"obs_{pat}{b}{'_untie' if UNTIE else ''}.json", "w"), indent=1)
