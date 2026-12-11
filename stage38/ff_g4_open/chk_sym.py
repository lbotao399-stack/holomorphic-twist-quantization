#!/usr/bin/env python3
"""How much does the order-g^4 open-colour test constrain?  A <-> B exchange (fhat_A fhat_B = fhat_B fhat_A):
 - the data (total and every family) are A<->B symmetric;
 - dimension of the A<->B-symmetric / antisymmetric parts of the complete 8-dim two-site space K;
 - the s_0-exact span (rank 3), its symmetric/antisymmetric parts, and the prediction's structures
   T1[c4]+T1[c5], Wch[zyx]-Wch[yzx] inside the symmetric part;  quotient (symmetric mod s_0-exact) dimension.
-> out/chk_sym.json"""
import json
import numpy as np
import lib38 as M
L, O = M.L, M.O
FF4 = M.S36 / "out" / "ff4_offshell.json"
SW = {"A": "B", "B": "A"}


def me4(op):
    return O.me(op, M.EXT4)


def swap_cd(cd):
    out = {}
    for (Fs, ds), e in cd.items():
        ck = (tuple(tuple(SW.get(x, x) for x in f) for f in Fs), tuple(tuple(SW.get(x, x) for x in p) for p in ds))
        out[ck] = out.get(ck, 0) + e
    return out


def rank(A):
    return int(np.linalg.matrix_rank(A, tol=1e-8)) if A.shape[1] else 0


if __name__ == "__main__":
    d = M.load_channel(FF4, "g4_LVVV")
    one, two, f1, f2 = M.split_sites(d, M.FREE4, M.family4)
    sp4 = M.Space(M.FREE4, M.SYMS4, nsample=900, seed=38)
    out = {}
    V = sp4.mat([two, swap_cd(two), one, swap_cd(one)])
    out["two_site_antisym_norm"] = float(np.linalg.norm(V[:, 0] - V[:, 1]))
    out["one_site_antisym_norm"] = float(np.linalg.norm(V[:, 2] - V[:, 3]))
    out["families_antisym_norm"] = {}
    for f, cd in f2.items():
        W = sp4.mat([cd, swap_cd(cd)])
        out["families_antisym_norm"][f] = float(np.linalg.norm(W[:, 0] - W[:, 1]))
    Kc = [me4(op) for _, op in M.K_basis()]
    Ks = [swap_cd(c) for c in Kc]
    Km, Ksm = sp4.mat(Kc), sp4.mat(Ks)
    out["dim_full"] = rank(Km)
    out["dim_sym"] = rank(Km + Ksm)
    out["dim_antisym"] = rank(Km - Ksm)
    Ex = sp4.mat([me4(M.chain_op("T4", pm)) for pm in M.PERMS])
    Exs = sp4.mat([swap_cd(me4(M.chain_op("T4", pm))) for pm in M.PERMS])
    out["dim_exact"] = rank(Ex)
    out["exact_antisym_part_norm"] = float(np.linalg.norm(Ex - Exs))
    t1s = me4(M.lin_comb([(1, M.T1(M.C4)), (1, M.T1(M.C5))]))
    wpr = me4(M.lin_comb([(1, M.chain_op("W", "zyx")), (-1, M.chain_op("W", "yzx"))]))
    P = sp4.mat([t1s, swap_cd(t1s), wpr, swap_cd(wpr)])
    out["T1sym_antisym_norm"] = float(np.linalg.norm(P[:, 0] - P[:, 1]))
    out["Wpair_antisym_norm"] = float(np.linalg.norm(P[:, 2] - P[:, 3]))
    S5 = np.hstack([P[:, [0, 2]], Ex])
    out["dim_span(T1sym, Wpair, exact)"] = rank(S5)
    out["dim_exact_sym_part"] = rank(Ex + Exs)
    out["dim_exact_antisym_part"] = rank(Ex - Exs)
    out["dim_span(T1sym, Wpair, exact_sym)"] = rank(np.hstack([P[:, [0, 2]], Ex + Exs]))
    out["dim_sym_mod_exact"] = out["dim_sym"] - out["dim_exact_sym_part"]
    print(json.dumps(out, indent=1))
    json.dump(out, open(M.OUT / "chk_sym.json", "w"), indent=1)
