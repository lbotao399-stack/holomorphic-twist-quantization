"""Stage 7: N=4 super Yang-Mills in N=1 form, twisted; couplings from the
master equation; reduction to the holomorphic fields.

  N1  free part reproduces the stage-1 twisted differentials (vector + 3 chirals)
  N2  matter-gauge couplings: one-dimensional solution space of the cubic master equation
  N3  superpotential: ratios fixed by the twisted differential
  N4  relative normalisation of matter and gauge couplings from the quartic master equation
  N5  reduced cubic vertex: types and coefficients
  N6  reduced cubic vertex is closed and satisfies Jacobi (colour-ordered external sector)
"""
import json, time
from n4 import *
from check_sym import CUBIC, only

LABV = ["B22", "A02", "B21", "B21", "A01", "A01", "B20", "c"]
LABC = ["g02", "g01", "g01", "b22", "g00", "b21", "b21", "b20"]
log = {}


def solve_all(md, dat):
    S = md.S
    S2 = dat["S2"]
    xv = nullspace([bracket(S, S2, dat["Tv"][k]) for k in CUBIC])
    assert len(xv) == 1
    nv = gq(Fr(1, 2)) / xv[0][0]
    S3v = S.add(*[S.scale(v * nv, dat["Tv"][k]) for v, k in zip(xv[0], CUBIC)])
    gn = list(dat["G"])
    xg = nullspace([bracket(S, S2, dat["G"][k]) for k in gn])
    un, ub = ["F phi phi", "phi psi psi"], ["Fb phib phib", "phib psib psib"]
    xu = nullspace([bracket(S, S2, dat["U"][k]) for k in un])
    xb = nullspace([bracket(S, S2, dat["U"][k]) for k in ub])
    return S3v, gn, xg, un, xu, ub, xb


def reduce_types(md, dsplit, pol):
    """restrict to the holomorphic fields; return {type: set of coefficients} and flavour patterns"""
    hpar = [dg % 2 for dg in dsplit["vector"]["hdeg"]] + [dg % 2 for dg in dsplit["chiral"]["hdeg"]] * 3
    SH = Space(hpar * len(md.modes), [])
    lab = LABV + [f"{l}" for l in LABC] * 3
    flav = [None] * 8 + [0] * 8 + [1] * 8 + [2] * 8
    hbase = [0, 8, 16, 24]
    cols = {}
    for mm in md.modes:
        mi = md.idx[mm]
        for bi, (name, idxs) in enumerate(blocks()):
            for j, col in at3(dsplit[name]["pip"], mm).items():
                cols[mi * N4 + idxs[j]] = {mi * 32 + hbase[bi] + a: v for a, v in col.items()}
    red = {}
    for mono, cf in pol.items():
        acc = {(): cf}
        for gen in mono:
            acc = SH.mul(acc, {(h,): v for h, v in cols.get(gen, {}).items()})
            if not acc:
                break
        red = SH.add(red, acc)
    types = {}
    for mono, cf in red.items():
        key = " ".join(sorted(lab[g % 32] for g in mono))
        fl = sorted(flav[g % 32] for g in mono if flav[g % 32] is not None)
        types.setdefault(key, {"coefficients": set(), "flavours": set()})
        types[key]["coefficients"].add(repr(cf)); types[key]["flavours"].add(tuple(fl))
    return {k: {"coefficients": sorted(v["coefficients"]), "flavours": sorted(v["flavours"])} for k, v in sorted(types.items())}


def main():
    t0 = time.time()
    dsplit = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    Lm = tuple(a + b for a, b in zip(P, K))
    col3 = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
    md = Modes(col3, N4, PAR4, NF4); S = md.S
    dat = build(md)
    r = {}
    S2g = gauge_fix(S, dat["S2"], dat["Psi"])
    Mtw = lift4(dsplit, "M_tw", md)
    r["N1 free part = stage-1 twisted differentials"] = all(
        not S.sub(bracket(S, S2g, {(g,): gq(1)}), {(j,): v for j, v in Mtw.get(g, {}).items()}) for g in range(S.n))
    S3v, gn, xg, un, xu, ub, xb = solve_all(md, dat)
    r["N2 matter-gauge couplings: solution space dimension"] = len(xg)
    nrm = gq(1) / xg[0][gn.index("psib sigb [V,psi]")]
    xg0 = [v * nrm for v in xg[0]]
    r["N2 couplings (psib sigb [V,psi] = 1)"] = {k: repr(v) for k, v in zip(gn, xg0)}
    r["N3 superpotential solution space dimensions (chiral, antichiral)"] = f"{len(xu)}, {len(xb)}"
    a_u = [v * (gq(1) / xu[0][0]) for v in xu[0]]; a_b = [v * (gq(1) / xb[0][0]) for v in xb[0]]
    r["N3 chiral vertex"] = {k: repr(v) for k, v in zip(un, a_u)}
    r["N3 antichiral vertex"] = {k: repr(v) for k, v in zip(ub, a_b)}
    print(f"cubic sector solved ({time.time()-t0:.0f}s)", flush=True)

    # ---- four-point mode set: relative normalisation t, Jacobi
    Q3_ = (Fr(1, 4), Fr(-2, 3), Fr(3, 7), Fr(1, 5))
    P4 = tuple(-(a + b + c_) for a, b, c_ in zip(P, K, Q3_))
    s = tuple(a + b for a, b in zip(P, K)); t_ = tuple(a + b for a, b in zip(K, Q3_))
    col4 = {P: (1, 2), K: (2, 3), Q3_: (3, 4), P4: (4, 1), s: (1, 3), t_: (2, 4)}
    col4.update({neg(m): (j, i) for m, (i, j) in list(col4.items())})
    ext = [P, K, Q3_, P4]
    md4 = Modes(col4, N4, PAR4, NF4); S4s = md4.S
    d4 = build(md4)
    S3v4, gn4, xg4, un4, xu4, ub4, xb4 = solve_all(md4, d4)
    S3m4 = S4s.add(*[S4s.scale(v, d4["G"][k]) for v, k in zip(xg0, gn)])
    A = only(md4, bracket(S4s, S3m4, S3m4), ext)
    B = only(md4, bracket(S4s, S3v4, S3m4), ext)
    matter_af = {md4.idx[m] * N4 + NF4 + 12 + j for m in md4.modes for j in range(24)}
    keys = [m for m in set(A) | set(B) if any(g in matter_af for g in m)]
    m0 = next(m for m in keys if m in A and m in B)
    tval = gq(0) - gq(2) * B[m0] / A[m0]
    r["N4 relative normalisation t of matter couplings"] = repr(tval)
    r["N4 quartic master equation on all terms with a matter antifield"] = all(
        not (A.get(m, gq(0)) * tval * tval + gq(2) * tval * B.get(m, gq(0))) for m in keys)
    print(f"normalisation fixed ({time.time()-t0:.0f}s)", flush=True)

    GC, GCB = Fr(2, 3), Fr(5, 7)
    def total_cubic(S_, S3v_, d_):
        mat = S_.add(*[S_.scale(v * tval, d_["G"][k]) for v, k in zip(xg0, gn)])
        w = S_.add(*[S_.scale(v * GC, d_["U"][k]) for v, k in zip(a_u, un)])
        wb = S_.add(*[S_.scale(v * GCB, d_["U"][k]) for v, k in zip(a_b, ub)])
        return S_.add(S3v_, mat, w, wb)
    S3 = total_cubic(S, S3v, dat)
    r["master equation at cubic order, full N=4 action"] = not bracket(S, dat["S2"], S3)
    S3g = gauge_fix(S, S3, dat["Psi"])
    types = reduce_types(md, dsplit, S3g)
    r["N5 reduced cubic vertex: types"] = types
    print(f"reduced cubic vertex classified ({time.time()-t0:.0f}s)", flush=True)

    R4 = S4s.automorphism(full(S4s, lift4(dsplit, "Pi", md4)))
    S3g4 = gauge_fix(S4s, total_cubic(S4s, S3v4, d4), d4["Psi"])
    RS3 = R4(S3g4)
    r["N6 reduced cubic vertex: self-bracket vanishes (external sector)"] = bool(RS3) and not only(md4, bracket(S4s, RS3, RS3), ext)
    r["N6 reduced cubic vertex is closed under the twisted differential"] = not bracket(S4s, gauge_fix(S4s, d4["S2"], d4["Psi"]), RS3)
    log.update(r)
    for k, v in r.items():
        if isinstance(v, dict):
            print(f"   {k}")
            for kk, vv in v.items():
                print(f"        {kk:28s} {vv}")
        else:
            print(f"   {k:72s} {v}")
    json.dump(log, open(os.path.join(OUT7, "check_n4.json"), "w"), indent=1)
    print(f"\n{time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
