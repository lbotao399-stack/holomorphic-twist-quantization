"""Stage 9: the admissible deformation complex of holomorphic BF + beta-gamma + cubic
potential in degrees -1 and 0, with matter.  Settles hypothesis (S) in the matrix setting.

Part 1  enumeration of the field types allowed by weight, twisted degree and U(1)' charge
Part 2  H^-1 and H^0 by exact linear algebra, for
          pure gauge; adjoint matter (nf = 1, 2, 3) with several potentials; left-module matter
        and comparison with the prediction
          H^0  = (cyclic cubic tensors) / (flavour algebra acting on the potential)
          H^-1 = stabiliser of the potential in the flavour algebra
"""
import sys, os, json, time, itertools
from fractions import Fraction as Fr
from hol import *
import sympy as sp

OUT = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- Part 1
def enumerate_types(r, k):
    """multisets of letters with total weight 4+k, twisted degree k, charge 0, at least two fields.
    letters: A0,A1,A2 (c, A01, A02), B0,B1,B2 (B^{2,p}), g0,g1,g2, b0,b1,b2, w, v"""
    a = 1 + r / 2
    L = {}
    for q in range(3):
        L[f"A{q}"] = (Fr(1), 1 - q, q)
        L[f"B{q}"] = (Fr(2), -q, q - 2)
        L[f"g{q}"] = (a, r - q, q - r)
        L[f"b{q}"] = (3 - a, 1 - q - r, q - 2 + r)
    L["w"] = (Fr(1), 0, 1)
    L["v"] = (Fr(1), 0, -1)
    names = sorted(L)
    out = []
    for n in range(2, 8):
        for combo in itertools.combinations_with_replacement(names, n):
            wt = sum(L[x][0] for x in combo)
            if wt != 4 + k:
                continue
            if sum(L[x][1] for x in combo) != k or sum(L[x][2] for x in combo) != 0:
                continue
            if sum(1 for x in combo if x not in "wv") < 2:
                continue
            out.append(combo)
    kinds = sorted({tuple(sorted(x[0] if x not in "wv" else x for x in c)) for c in out})
    return kinds


# ---------------------------------------------------------------- Part 2
def basis(T):
    """ordered names and the functionals on both mode sets"""
    nf = T.nf
    out = {}
    for tag, h in (("3", T.h3), ("4", T.h4)):
        t, A, c, a = h.tr, h.A, h.c, h.a
        d = {}
        d["Nc"] = t(h.B22 * c)
        d["N1"] = h.add(*[t(h.B21[k] * A[k]) for k in range(2)])
        d["N2"] = t(h.B20 * a)
        d["Q1"] = t(h.B20 * (dw(A[1], 0) - dw(A[0], 1)))
        d["Q2"] = h.add(*[t(h.B21[k] * dw(c, k)) for k in range(2)])
        dvA = dv(A[0], 0) + dv(A[1], 1)
        d["Q3"] = t(dvA * dvA)
        d.update(h.gauge_cubic())
        for i in range(nf):
            for j in range(nf):
                d[f"n1_{i}{j}"] = t(h.b22[i] * h.g0[j])
                d[f"n2_{i}{j}"] = h.add(*[t(h.b21[i][k] * h.g1[j][k]) for k in range(2)])
                d[f"n3_{i}{j}"] = t(h.b20[i] * h.g3[j])
                d[f"K1_{i}{j}"] = h.K1(i, j)
                d[f"K2_{i}{j}"] = h.K2(i, j)
                for side in "LR":
                    for nm, p in h.matter_cubic(i, j, side).items():
                        d[f"{nm}{side}_{i}{j}"] = p
                for k in range(nf):
                    d[f"W1_{i}{j}{k}"] = h.W1(i, j, k)
                    d[f"W2_{i}{j}{k}"] = h.W2(i, j, k)
        out[tag] = d
    names = list(out["3"])
    Cm1 = [n for n in names if n[0] in "Nn"]
    C0 = [n for n in names if n not in Cm1]
    return out, Cm1, C0


def cohomology(T, B, Cm1, C0):
    dv_ = {n: T.dvec(B["3"][n], B["4"][n]) for n in Cm1 + C0}
    rk_m1, ker_m1 = echelon([dv_[n] for n in Cm1])
    rk_0, ker_0 = echelon([dv_[n] for n in C0])
    indep0, _ = echelon([{("3", m): v for m, v in B["3"][n].items()} for n in C0])
    # is the kernel on C^0 exhausted by d(C^-1) and the closed cubic functions of gamma alone?
    Wn = [n for n in C0 if n.startswith("W")]
    _, kerW = echelon([dv_[n] for n in Wn])
    h3 = T.h3
    closedW = [{("3", m): v for m, v in h3.lin([x.get(i, gq(0)) for i in range(len(Wn))], [B["3"][n] for n in Wn]).items()}
               for x in kerW]
    im = [{k_: v for k_, v in dv_[n].items() if k_[0] == "3"} for n in Cm1]
    span, _ = echelon(im + closedW)
    extra = dict(closedW=len(kerW), span=span)
    return dict(dimCm1=len(Cm1), dimC0=len(C0), indepC0=indep0, rank_m1=rk_m1,
                Hm1=len(Cm1) - rk_m1, kerC0=len(C0) - rk_0, H0=len(C0) - rk_0 - rk_m1,
                closed_cubic_in_gamma=extra["closedW"],
                kernel_is_image_plus_closed_cubics=(extra["span"] == len(C0) - rk_0)), ker_0, ker_m1


def cyclic_basis(nf):
    seen, reps = set(), []
    for w in itertools.product(range(nf), repeat=3):
        cls = min(w[s:] + w[:s] for s in range(3))
        if cls not in seen:
            seen.add(cls)
            reps.append(cls)
    return reps


def predicted(nf, h):
    """h: dict cyclic word -> coefficient (cyclic tensor).  rank of gl(nf) acting on it"""
    reps = cyclic_basis(nf)
    canon = lambda w: min(w[s:] + w[:s] for s in range(3))
    full = {w: h.get(canon(w), 0) for w in itertools.product(range(nf), repeat=3)}
    rows = []
    for a in range(nf):
        for b in range(nf):                      # m = E_ab : gamma_a -> gamma_b direction
            img = {r_: 0 for r_ in reps}
            for w, val in full.items():
                if not val:
                    continue
                for pos in range(3):
                    if w[pos] == a:
                        w2 = w[:pos] + (b,) + w[pos + 1:]
                        img[canon(w2)] += val
            rows.append([img[r_] for r_ in reps])
    rk = sp.Matrix(rows).rank() if rows else 0
    return len(reps) - rk, nf * nf - rk, len(reps)


def potential(T, h, sigma):
    """W_h = sum h^{ijk} (W1 + sigma W2), on both mode sets"""
    canon = lambda w: min(w[s:] + w[:s] for s in range(3))
    res = []
    for hh in (T.h3, T.h4):
        acc = {}
        for w in itertools.product(range(T.nf), repeat=3):
            val = h.get(canon(w), 0)
            if val:
                acc = hh.add(acc, hh.S.scale(gq(val), hh.add(hh.W1(*w), hh.S.scale(sigma, hh.W2(*w)))))
        res.append(acc)
    return res


def main():
    t0 = time.time()
    log = {}
    for r in (Fr(2, 3), Fr(1, 2), Fr(4, 5)):
        log[f"types, r={r}"] = {f"degree {k}": [" ".join(x) for x in enumerate_types(r, k)] for k in (-1, 0)}
        print(f"r = {r}")
        for k in (-1, 0):
            print(f"   degree {k}:", log[f"types, r={r}"][f"degree {k}"])

    # sign sigma of the (0,1)(0,1)(0,0) component, from one flavour
    T1 = Theory(1, "adjoint")
    B, Cm1, C0 = basis(T1)
    _, ker = echelon([T1.dvec(B["3"][n], B["4"][n]) for n in ("W1_000", "W2_000")])
    sigma = ker[0][1] / ker[0][0]
    log["closed cubic for one flavour: W1 + sigma W2, sigma"] = repr(sigma)
    print("sigma =", sigma)

    cases = [("pure gauge", 0, "none", None),
             ("adjoint nf=1, W=0", 1, "adjoint", {}),
             ("adjoint nf=1, W=tr g^3", 1, "adjoint", {(0, 0, 0): 1}),
             ("left module nf=1", 1, "left", {}),
             ("adjoint nf=2, W=0", 2, "adjoint", {}),
             ("adjoint nf=2, W=tr g1^3 + tr g2^3", 2, "adjoint", {(0, 0, 0): 1, (1, 1, 1): 1}),
             ("adjoint nf=2, W=tr g1 g1 g2", 2, "adjoint", {(0, 0, 1): 1}),
             ("left module nf=2", 2, "left", {}),
             ("adjoint nf=3, W=0", 3, "adjoint", {}),
             ("adjoint nf=3, W=eps (N=4)", 3, "adjoint", {(0, 1, 2): 1, (0, 2, 1): -1}),
             ("adjoint nf=3, W=eps + tr g1^3 (generic-like)", 3, "adjoint", {(0, 1, 2): 1, (0, 2, 1): -1, (0, 0, 0): 1})]
    if len(sys.argv) > 1:
        cases = [c for c in cases if c[1] <= int(sys.argv[1])]
    for name, nf, matter, h in cases:
        t1 = time.time()
        T = Theory(nf, matter)
        B, Cm1, C0 = basis(T)
        if h:
            T.set_potential(*potential(T, h, sigma))
            closed = not T.dvec(T.W3, T.W4)
        else:
            closed = True
        res, ker0, kerm1 = cohomology(T, B, Cm1, C0)
        res["potential closed"] = closed
        res["master equation"] = all(v is True or isinstance(v, int) for v in T.log.values())
        if matter == "adjoint":
            p0, pm1, marg = predicted(nf, h or {})
            res["predicted H0, H-1"] = [p0, pm1]
            res["agrees"] = (res["H0"] == p0 and res["Hm1"] == pm1)
        elif matter == "left":
            res["predicted H0, H-1"] = [0, nf * nf]
            res["agrees"] = (res["H0"] == 0 and res["Hm1"] == nf * nf)
        else:
            res["predicted H0, H-1"] = [0, 0]
            res["agrees"] = (res["H0"] == 0 and res["Hm1"] == 0)
        # is the kernel of d on C^0 spanned by d(C^-1) and cubic functions of gamma alone?
        W_only = all(all(C0[i].startswith("W") for i in x) for x in ker0) if False else None
        log[name] = res
        print(f"{name:48s} {res}   ({time.time()-t1:.0f}s)")
        json.dump(log, open(os.path.join(OUT, "check_S.json"), "w"), indent=1, default=str)
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
