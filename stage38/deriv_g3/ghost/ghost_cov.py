#!/usr/bin/env python3
"""Stage 38 / deriv_g3 / ghost: identify the obstruction.  Builds the system of ghost38.build('A', 0) with extra columns
  L8   : Wch'[perm] L8 = V_b lbar_a d^a f, six chains (the representative found by ghost_min.py);
  CA   : F_{A X u} V_{+b}^X lift0_{uB}   (engine: nabla = d + [V, .], so (nabla_b f)_A - (d_b f)_A = F_{AXu} V_b^X f^u);
  CB   : F_{B X v} V_{+b}^X lift0_{Av};
  Delta: lift_A + lift_B - i P_tot lift0   (failure of the covariant lift s08:eq:lift to commute with d on open colour);
  dY0  : i P_tot (target_0 - 1/4 Pairs_0)  (d of the solved m = n = 0 problem);
  yB   : the target of word B, as a column of the same compressed system (A + B bookkeeping).
-> out/system_cov_A0.npz (read by verdict.py)"""
import sys, time
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ghost38 as G   # noqa: E402

T, BS, A, O, L = G.T, G.BS, G.A, G.O, G.L
LG = L.LEGS
I = sp.I
B_IDX = 0


def times_iP(cd, nleg):
    P = sum(LG[i]["p"][B_IDX] for i in range(nleg))
    return {k: sp.expand(I * P * sp.sympify(v)) for k, v in cd.items()}


def lift0_rot(open_name):
    """F_{open X u} V_b^X lift0_{u, other}, lift0 = -1/2 c4(f, lb) (nabla_a f) lb^a + 1/2 c4(lb, f) lb_a nabla^a f"""
    def col(x, y, z):
        u, w = O.fresh(), O.fresh()
        if open_name == "A":         # F_{A x u} c4_{uB}(y, z) = F_{A x u} F_{u y w} F_{w B z}
            return [("F", "A", x, u), ("F", u, y, w), ("F", w, "B", z)]
        return [("F", "B", x, u), ("F", "A", y, w), ("F", w, u, z)]   # F_{B x u} c4_{Au}(y, z)
    t1 = BS.tri_sum(lambda a, c: (O.Vp(B_IDX), BS.nab(BS.f(), a), BS.lb(c)), col)
    t2 = BS.tri_sum(lambda a, c: (O.Vp(B_IDX), BS.lb(a), BS.nab(BS.f(), c)), col)
    return O.add(O.scale(t1, -0.5), O.scale(t2, 0.5))


def extra(pat, b):
    assert pat == "A" and b == B_IDX
    cols = []
    for p in BS.PERMS:
        fn = BS.wch_lorentz(b)[7][1]
        cols.append((f"Wch'[{p}] L8 V_b lb_a (d^a f)", "L8", {"g3": A.me(BS.tri_sum(fn, BS.chain_col(p)), G.EXT3)}))
    cols.append(("C_A = F_AXu V_b^X lift0_uB", "CA", {"g3": A.me(lift0_rot("A"), G.EXT3)}))
    cols.append(("C_B = F_BXv V_b^X lift0_Av", "CB", {"g3": A.me(lift0_rot("B"), G.EXT3)}))
    # Delta
    dl = {}
    for blk, ext, nleg in (("g2", G.EXT2, 2), ("g3", G.EXT3, 3)):
        lA, lB, l0 = A.me(BS.lift("A", b), ext), A.me(BS.lift("B", b), ext), A.me(BS.lift0(), ext)
        dl[blk] = L.add_cdict(L.add_cdict(lA, lB), times_iP(l0, nleg), -1)
    cols.append(("Delta = lift_A + lift_B - iP lift0", "Delta", dl))
    # d of the m = n = 0 target (kappa_P = 1/4)
    g2, g3 = A.files("0", 0)
    D2, D3 = A.load_total(g2)[2], A.load_total(g3)[2]
    L0 = BS.lift0()
    P0 = G.pairs_P("0", 0)
    t2 = L.add_cdict(D2, A.me(L0, G.EXT2), -1)
    t3 = L.add_cdict(L.add_cdict(D3, A.me(L0, G.EXT3), -1), A.me(P0, G.EXT3), -0.25)
    t3c = L.add_cdict({}, A.me(P0, G.EXT3c), -0.25)
    cols.append(("dY0 = iP (target_0 - 1/4 P_0)", "dY0", {"g2": times_iP(t2, 2), "g3": times_iP(t3, 3), "g3c": times_iP(t3c, 3)}))
    # target of word B
    g2, g3 = A.files("B", b)
    D2, D3 = A.load_total(g2)[2], A.load_total(g3)[2]
    LB = BS.lift("B", b)
    PB = G.pairs_P("B", b)
    cols.append(("y_B", "yB", {"g2": L.add_cdict(D2, A.me(LB, G.EXT2), -1),
                               "g3": L.add_cdict(L.add_cdict(D3, A.me(LB, G.EXT3), -1), A.me(PB, G.EXT3), -0.25),
                               "g3c": L.add_cdict({}, A.me(PB, G.EXT3c), -0.25)}))
    return cols


if __name__ == "__main__":
    t0 = time.time()
    blocks, names, groups, info = G.build("A", B_IDX, extra)
    np.savez_compressed(G.OUT / "system_cov_A0.npz", g2=blocks["g2"], g3=blocks["g3"], g3c=blocks["g3c"],
                        names=np.array(names), groups=np.array(groups))
    print("saved", len(names), "columns", round(time.time() - t0, 1), flush=True)
