"""Stage 4: twisted non-Abelian super Yang-Mills and its reduction to the
holomorphic fields, on colour-ordered momentum modes (exact arithmetic).

  S1  cubic master equation: one-dimensional solution space
  S2  quartic master equation fixes the V^4 coefficient
  S3  gauge-fixed free part reproduces the stage-1 twisted differential
  S4  reduced cubic vertex: only the four holomorphic-BF types, constant coefficients
  S5  reduced quartic vertex (contact + acyclic trees in both channels) vanishes
  S6  the reduced cubic vertex alone is closed and satisfies Jacobi
"""
import json, time
from sym import *
from setup3 import split_data, lift as lift3, at as at3, neg, full

log = {}
A_TYPE = {7: "c", 4: "A01", 5: "A01", 1: "A02"}          # minimal basis positions (stage 1)
B_TYPE = {0: "B22", 2: "B21", 3: "B21", 6: "B20"}
CUBIC = ["f[V,V]", "lamb[V,lam]", "V+[V,c]", "lam+[lam,c]", "lamb+[lamb,c]", "D+[D,c]", "c+cc",
         "lam+ sig xi [V,V]", "D+ xi sig [V,lamb]"]


def solve_cubic(S, S2, T):
    ns = nullspace([bracket(S, S2, T[k]) for k in CUBIC])
    assert len(ns) == 1
    x = ns[0]
    norm = gq(Fr(1, 2)) / x[0]                             # normalise the F^2 cubic coefficient to 1/2
    return [v * norm for v in x]


def only(md, pol, modes):
    key = tuple(sorted(md.idx[m] for m in modes))
    return {m: cf for m, cf in pol.items() if md.support(m) == key}


def reduce_to_H(md, d, pol):
    """restrict to the holomorphic fields and express in minimal coordinates eta_a(mode)"""
    nh = d["DH"].shape[0]
    SH = Space([dg % 2 for dg in d["hdeg"]] * len(md.modes), [])
    pip = {m: at3(d["pip"], m) for m in md.modes}
    red = {}
    for mono, cf in pol.items():
        acc = {(): cf}
        for gen in mono:
            mi, I_ = divmod(gen, md.n)
            col = pip[md.modes[mi]].get(I_, {})
            acc = SH.mul(acc, {(mi * nh + a,): v for a, v in col.items()})
            if not acc:
                break
        red = SH.add(red, acc)
    return red, nh


def cubic_run(P, K, d):
    Lm = tuple(a + b for a, b in zip(P, K))
    col = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
    md = Modes(col, N, PAR, NF); S = md.S
    S2, T, Tq, Psi = structures(md)
    x = solve_cubic(S, S2, T)
    S3 = S.add(*[S.scale(v, T[k]) for v, k in zip(x, CUBIC)])
    S2g, S3g = gauge_fix(S, S2, Psi), gauge_fix(S, S3, Psi)
    r = {"S1 cubic coefficients": {k: repr(v) for k, v in zip(CUBIC, x)}}
    # S3: free gauge-fixed part against the stage-1 matrices
    Mtw = lift3(d, "M_tw", md.modes, md.idx)
    ok = True
    for g in range(S.n):
        img = bracket(S, S2g, {(g,): gq(1)})
        ref = {(j,): v for j, v in Mtw.get(g, {}).items()}
        ok = ok and not S.sub(img, ref)
    r["S3 gauge-fixed free part = stage-1 twisted differential"] = ok
    r["S1 master equation at cubic order in the gauge-fixed frame"] = not bracket(S, S2g, S3g)
    # S4: reduced cubic vertex
    red, nh = reduce_to_H(md, d, S3g)
    types = {}
    for mono, cf in red.items():
        t = tuple(sorted((B_TYPE.get(g % nh) or A_TYPE[g % nh]) for g in mono))
        types.setdefault(t, set()).add(repr(cf))
    r["S4 reduced cubic vertex: component types and coefficients"] = {" ".join(k): sorted(v) for k, v in sorted(types.items())}
    r["S4 each term has exactly one B-type leg"] = all(sum(1 for g in mono if g % nh in B_TYPE) == 1 for mono in red)
    return r


def quartic_run(P1, P2, P3, d):
    P4 = tuple(-(a + b + c) for a, b, c in zip(P1, P2, P3))
    s = tuple(a + b for a, b in zip(P1, P2)); t = tuple(a + b for a, b in zip(P2, P3))
    col = {P1: (1, 2), P2: (2, 3), P3: (3, 4), P4: (4, 1), s: (1, 3), t: (2, 4)}
    col.update({neg(m): (j, i) for m, (i, j) in list(col.items())})
    md = Modes(col, N, PAR, NF); S = md.S
    S2, T, Tq, Psi = structures(md)
    x = solve_cubic(S, S2, T)
    S3 = S.add(*[S.scale(v, T[k]) for v, k in zip(x, CUBIC)])
    ext = [P1, P2, P3, P4]
    r = {}
    # S2: quartic master equation on the external colour-ordered sector
    A = only(md, bracket(S, S2, Tq), ext)
    Bq = only(md, S.scale(Fr(1, 2), bracket(S, S3, S3)), ext)
    m0 = next(iter(A))
    y = gq(0) - Bq.get(m0, gq(0)) / A[m0]
    r["S2 V^4 coefficient y in y Tr([V,V][V,V])"] = repr(y)
    r["S2 master equation at quartic order (external sector)"] = bool(A) and not S.add(S.scale(y, A), Bq)
    S4 = S.scale(y, Tq)
    S3g, S4g = gauge_fix(S, S3, Psi), gauge_fix(S, S4, Psi)

    # S5: reduced quartic vertex
    D0 = S.laplacian(1)
    R = S.automorphism(full(S, lift3(d, "Pi", md.modes, md.idx)))

    def channel(u, legsA, legsB):
        """acyclic tree: vertex(legsA, -u) joined to vertex(legsB, u) by the propagator h'"""
        Dh = S.derivation(lift3(d, "hp", md.modes, md.idx, only=[u, neg(u)]), 1)
        dh = lambda p: S.scale(Fr(-1, 2), S.add(Dh(D0(p)), D0(Dh(p))))
        VA, VB = only(md, S3g, legsA + [neg(u)]), only(md, S3g, legsB + [u])
        iA, iB = index(VA), index(VB)
        gx = [md.gen(I_, neg(u)) for I_ in range(md.n)]
        gy = [md.gen(I_, u) for I_ in range(md.n)]
        out = {}
        for xg in gx:
            if xg not in iA:
                continue
            dA = S.dl(xg, iA[xg])
            for yg in gy:
                if yg not in iB:
                    continue
                r_ = S.mmul((xg,), (yg,))
                if r_ is None:
                    continue
                k = dh({r_[1]: gq(r_[0])})
                if not k:
                    continue
                kv = k[()]
                sg = -1 if (S.par[xg] and S.par[yg]) else 1
                out = S.add(out, S.scale(kv * sg, S.mul(dA, S.dl(yg, iB[yg]))))
        # cross-check the kernel formula against the operator on a small piece
        sa = dict(list(VA.items())[:25]); sb = dict(list(VB.items())[:25])
        chk = {}
        ia, ib = index(sa), index(sb)
        for xg in gx:
            for yg in gy:
                if xg in ia and yg in ib:
                    r_ = S.mmul((xg,), (yg,))
                    if r_ is None:
                        continue
                    k = dh({r_[1]: gq(r_[0])})
                    if k:
                        sg = -1 if (S.par[xg] and S.par[yg]) else 1
                        chk = S.add(chk, S.scale(k[()] * sg, S.mul(S.dl(xg, ia[xg]), S.dl(yg, ib[yg]))))
        assert not S.sub(chk, dh(S.mul(sa, sb))), "kernel contraction formula"
        return out
    tree_s = channel(s, [P1, P2], [P3, P4])
    tree_t = channel(t, [P2, P3], [P4, P1])
    contact = only(md, S4g, ext)
    r["S5 sizes (contact, s-tree, t-tree) before restriction"] = f"{len(contact)}, {len(tree_s)}, {len(tree_t)}"
    Rc, Rs, Rt = R(contact), R(tree_s), R(tree_t)
    r["S5 restricted pieces (contact, s-tree, t-tree) each vanish"] = f"{not Rc}, {not Rs}, {not Rt}"
    r["S5 reduced quartic vertex = 0"] = not S.add(Rc, Rs, Rt)
    # S6: the reduced cubic vertex alone solves the master equation (Jacobi), external sector
    RS3 = R(S3g)
    jac = only(md, bracket(S, RS3, RS3), ext)
    r["S6 reduced cubic vertex: self-bracket vanishes (external sector)"] = bool(RS3) and not jac
    S2g = gauge_fix(S, S2, Psi)
    r["S6 reduced cubic vertex is closed under the twisted differential"] = not bracket(S, S2g, RS3)
    return r


if __name__ == "__main__":
    t0 = time.time()
    d = split_data("vector")
    P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    P2_, K2_ = (Fr(-3, 4), Fr(2, 5), Fr(1, 6), Fr(5, 3)), (Fr(1, 9), Fr(7, 2), Fr(-2, 3), Fr(4, 5))
    ra, rb = cubic_run(P, K, d), cubic_run(P2_, K2_, d)
    ra["S4 same reduced cubic vertex at a second momentum set"] = (
        ra["S4 reduced cubic vertex: component types and coefficients"] == rb["S4 reduced cubic vertex: component types and coefficients"])
    log["cubic"] = ra
    print(f"cubic done {time.time()-t0:.1f}s")
    Q3 = (Fr(1, 4), Fr(-2, 3), Fr(3, 7), Fr(1, 5))
    log["quartic"] = quartic_run(P, K, Q3, d)
    for part in log.values():
        for k, v in part.items():
            if isinstance(v, dict):
                print(f"   {k}")
                for kk, vv in v.items():
                    print(f"        {kk:24s} {vv}")
            else:
                print(f"   {k:66s} {v}")
    json.dump(log, open("check_sym.json", "w"), indent=1)
    print(f"\n{time.time()-t0:.1f}s")
