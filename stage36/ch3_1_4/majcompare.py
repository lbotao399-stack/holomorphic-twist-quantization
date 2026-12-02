#!/usr/bin/env python3
"""Stage 36 / Ch3-1: exact all-order comparison of the single-Majorana BMHV class with eq:all-16-general.

(1) symbolic colour: every engine colour factor is reduced with the representation property, Jacobi and the invariance
    of W, Wbar ONLY (stage26/chiral/gcompare.reduce).  Non-covariant contractions (two rho's contracted row-to-row or
    column-to-column through the reference pairing delta_{IJ}) are not reducible and stay as separate networks.
    Densities on the fan cells (Dirichlet pushforward, stage26/chiral/ncell.py) are compared network by network,
    pointwise or after integration by parts in theta_1 - theta_2 (exact sympy, every derivative order).
(2) numeric colour: where (1) leaves a difference, the residual sum_k (DR - HK)_k N_k is evaluated with the numeric
    colour tensors N_k of specific representations: su(3) 3+3bar+1 with Wbar = 1 x (3 . 3bar) (complex in the unitary
    basis), su(3) 3 (genuinely complex, Wbar = 0), su(3) adjoint (real; control) with Wbar = d_abc.
Usage: python3 majcompare.py VARIANT ["X Y" ...]  -> out/majcompare_<VARIANT>.json
"""
import gc, itertools, json, sys, time
from collections import defaultdict
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
import majmodel as MJ  # noqa: F401  (paths)
import ntaylor as NT
import ncell as NC
import gcompare as GC
import dpost as DP
import rep as RP

NT.HERE = HERE                     # read this folder's out/*.pkl


# ------------------------------------------------------------------------------------------------ representations
def sym3(T):
    return sum(np.transpose(T, p) for p in itertools.permutations(range(3))) / 6


def reps():
    t = RP.su_basis(3)
    F = RP.structure(t)
    z3 = np.zeros((3, 3))
    out = {}
    # 3 + 3bar + 1, unitary basis: rho = diag(t, -t^T, 0)
    rho = np.array([np.block([[r, z3, np.zeros((3, 1))], [z3, -r.T, np.zeros((3, 1))], [np.zeros((1, 7))]])
                    for r in RP.rep_fund(t)])
    W = np.zeros((7, 7, 7), dtype=complex)
    for i in range(3):
        W[i, 3 + i, 6] = 1.0
    out["su3_3+3b+1"] = dict(F=F, rho=rho, Yb=sym3(W) * 6, Y=sym3(W) * 6)
    out["su3_3"] = dict(F=F, rho=RP.rep_fund(t), Yb=np.zeros((3, 3, 3)), Y=np.zeros((3, 3, 3)))
    adj = RP.rep_adjoint(t)
    d = np.einsum("aij,bjk,cki->abc", t, t, t) + np.einsum("aij,cjk,bki->abc", t, t, t)
    out["su3_adj"] = dict(F=F, rho=adj, Yb=d, Y=d)
    for k, v in out.items():           # invariance checks of the superpotential tensors (rule 3 of gcompare)
        r, Yb = v["rho"], v["Yb"]
        inv = np.einsum("aRm,PQm->aRPQ", r, Yb) + np.einsum("aPm,RQm->aRPQ", r, Yb) + np.einsum("aQm,PRm->aRPQ", r, Yb)
        invY = np.einsum("amR,PQm->aRPQ", r, v["Y"]) + np.einsum("amP,RQm->aRPQ", r, v["Y"]) + \
            np.einsum("amQ,PRm->aRPQ", r, v["Y"])
        v["Wbar_invariant"] = float(np.abs(inv).max()) < 1e-12
        v["W_invariant"] = float(np.abs(invY).max()) < 1e-12
        v["real_in_basis"] = float(np.abs(r + np.transpose(r, (0, 2, 1))).max()) < 1e-12
    return out


def net_tensor(bk, R, free):
    """numeric tensor of a reduced network bk = (factors, dpairs) over the free names `free`"""
    facs, dps = bk
    tens, subs, space = [], [], {}
    for f in facs:
        if f[0] == "F":
            tens.append(R["F"]); subs.append(f[1:])
            for x in f[1:]:
                space[x] = "adj"
        elif f[0] == "r":
            tens.append(R["rho"]); subs.append(f[2:])
            space[f[2]] = "adj"; space[f[3]] = "rep"; space[f[4]] = "rep"
        elif f[0] in ("Y", "Yb"):
            tens.append(R[f[0]]); subs.append(f[1:])
            for x in f[1:]:
                space[x] = "rep"
        else:
            raise ValueError(f)
    for a, b in dps:
        s = space.get(a) or space.get(b)
        dim = R["F"].shape[0] if s == "adj" else R["rho"].shape[1]
        tens.append(np.eye(dim)); subs.append((a, b))
    names = sorted({x for s in subs for x in s} | set(free))
    lt = {n: chr(ord("a") + i) for i, n in enumerate(names)}
    return np.einsum(",".join("".join(lt[x] for x in s) for s in subs) + "->" + "".join(lt[n] for n in free), *tens)


def net_names(bk):
    facs, dps = bk
    out = set()
    for f in facs:
        out |= set(f[1:] if f[0] in ("F", "Y", "Yb") else f[2:])
    for p in dps:
        out |= set(p)
    return out


def noncovariant(bk, X=None, Y=None, lk=None):
    """True if the network is not an R-covariant contraction.  Index positions: rho(a)_{IJ} = -i (t_a)^I_J has an upper
    row and a lower column; Wbar^{IJK} upper, y_{IJK} lower.  A dummy must pair one upper with one lower slot.  Free
    names: input phibar_I (A or B) sits in a lower slot, input psi^I in an upper slot; an output phibar_K (letter PB)
    sits in an upper slot, an output psi^K (letter PS) in a lower slot.  Without X, Y, lk only dummies are checked."""
    facs, dps = bk
    occ = defaultdict(list)
    for f in facs:
        if f[0] == "r":
            occ[f[3]].append("up"); occ[f[4]].append("down")
        elif f[0] == "Yb":
            for x in f[1:]:
                occ[x].append("up")
        elif f[0] == "Y":
            for x in f[1:]:
                occ[x].append("down")
    need = {}
    if X is not None:
        for nm, L in (("A", X), ("B", Y)):
            k = L.split(":")[0]
            if k == "phib":
                need[nm] = ["down"]
            elif k == "Psi":
                need[nm] = ["up"]
        lt = dict(zip(["cc0", "cc1", "F0", "F1", "PB0", "PB1", "PS0", "PS1"], lk))
        for nm, leg in (("C", 0), ("D", 1)):
            if lt[f"PB{leg}"]:
                need[nm] = ["up"]
            elif lt[f"PS{leg}"]:
                need[nm] = ["down"]
    for x, o in occ.items():
        if x in ("A", "B", "C", "D"):
            if x in need and sorted(o) != need[x]:
                return True
        elif sorted(o) != ["down", "up"]:
            return True
    return False


# ------------------------------------------------------------------------------------------------ comparison
def compare_family(variant, X, Y, chans, R_all, seed=3):
    dr = NC.dr_densities(variant, X, Y, chans)
    hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
    hk = NC.hk_densities(X, Y, hk_chans, ["P"])
    entries = {}
    for key in set(dr) | set(hk):
        d = sp.expand(dr.get(key, 0) - hk.get(key, 0))
        entries[key] = dict(pointwise_equal=(d == 0), HK_zero=(sp.expand(hk.get(key, 0)) == 0),
                            noncov=noncovariant(key[0], X, Y, key[1]))
    bad = {(k[0], k[1]) for k, v in entries.items() if not v["pointwise_equal"]}
    cdr = NC.canonical({k: v for k, v in dr.items() if (k[0], k[1]) in bad})
    chk = NC.canonical({k: v for k, v in hk.items() if (k[0], k[1]) in bad})
    canon_diff = {}
    for nk in bad:
        pieces = set(cdr.get(nk, {})) | set(chk.get(nk, {}))
        diffs = {}
        for pc in pieces:
            d = sp.expand(sp.numer(sp.together(cdr.get(nk, {}).get(pc, 0) - chk.get(nk, {}).get(pc, 0))))
            if d != 0:
                diffs[pc] = d
        canon_diff[nk] = diffs
    symbolic_ok = all(not v for v in canon_diff.values())
    # numeric colour: residual per (letters, piece), summed over networks, at random kinematic points
    free = ["A", "B", "C", "D"]
    rng = np.random.default_rng(seed)
    syms = sorted({s for v in canon_diff.values() for e in v.values() for s in e.free_symbols}, key=str)
    pts = [{s: complex(rng.normal(), rng.normal()) for s in syms} for _ in range(2)]
    numeric = {}
    for rn, R in R_all.items():
        acc = defaultdict(lambda: 0)
        scale = 0.0
        for (bk, lk), diffs in canon_diff.items():
            names = [n for n in free if n in net_names(bk)]
            T = net_tensor(bk, R, names)
            for pc, e in diffs.items():
                f = sp.lambdify(syms, e, "numpy") if syms else (lambda *a, e=e: complex(e))
                for ip, pt in enumerate(pts):
                    val = complex(f(*[pt[s] for s in syms]))
                    acc[(lk, pc, ip, tuple(names))] = acc[(lk, pc, ip, tuple(names))] + val * T
                    scale = max(scale, abs(val) * float(np.abs(T).max()))
        mx = max((float(np.abs(v).max()) for v in acc.values()), default=0.0)
        numeric[rn] = dict(max_residual=mx, scale=scale, vanishes=mx < 1e-9 * max(1.0, scale))
    return dict(symbolic_all_equal=symbolic_ok, entries=entries, canon_diff=canon_diff, numeric=numeric, dr=dr, hk=hk)


def summarize(res, X, Y):
    out = dict(symbolic_all_equal=res["symbolic_all_equal"], numeric=res["numeric"])
    out["n_entries"] = len(res["entries"])
    out["n_pointwise_equal"] = sum(1 for v in res["entries"].values() if v["pointwise_equal"])
    out["differing_networks"] = []
    for nk, diffs in res["canon_diff"].items():
        if diffs:
            out["differing_networks"].append(dict(network=str(nk[0]), letters=str(nk[1]), noncovariant=noncovariant(nk[0], X, Y, nk[1]),
                                                  pieces={str(k): str(v)[:400] for k, v in diffs.items()}))
    out["noncovariant_networks_in_DR"] = sorted({str(k[0]) for k in res["dr"] if noncovariant(k[0], X, Y, k[1]) and
                                                 sp.expand(res["dr"][k]) != 0})
    out["HK_networks_flagged_noncov"] = sorted({str(k[0]) for k in res["hk"] if noncovariant(k[0], X, Y, k[1]) and
                                                 sp.expand(res["hk"][k]) != 0})
    out["noncov_networks_in_some_DR_part"] = res.get("noncov_parts", [])
    return out


def main():
    variant = sys.argv[1]
    FAMS = NT.fams("P")
    names = sys.argv[2:] or [n for n in FAMS if "lb" not in n]
    R_all = reps()
    p = HERE / "out" / f"majcompare_{variant}.json"
    old = json.load(open(p)) if p.exists() else {}
    old["_reps"] = {k: dict(Wbar_invariant=v["Wbar_invariant"], W_invariant=v["W_invariant"],
                            real_in_basis=v["real_in_basis"]) for k, v in R_all.items()}
    for name in names:
        X, Y, chans = FAMS[name]
        chans = NT.with_ghost_channels(chans)
        t0 = time.time()
        try:
            res = compare_family(variant, X, Y, chans, R_all)
        except FileNotFoundError as e:
            print(name, "not computed:", e, flush=True)
            continue
        s = summarize(res, X, Y)
        old[name] = s
        print(f"{variant} {name:14s} symbolic equal: {s['symbolic_all_equal']}  numeric vanish: "
              f"{ {k: v['vanishes'] for k, v in s['numeric'].items()} }  noncov DR networks: "
              f"{len(s['noncovariant_networks_in_DR'])}  ({time.time() - t0:.0f}s)", flush=True)
        for d in s["differing_networks"]:
            print("      DIFFER", "noncov" if d["noncovariant"] else "cov", d["network"][:110], d["letters"][:40], flush=True)
        json.dump(old, open(p, "w"), indent=1, default=str)
        del res
        gc.collect()


if __name__ == "__main__":
    main()
