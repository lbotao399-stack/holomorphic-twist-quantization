"""Stage 17: closed loops of acyclic (contact) lines in the split gauge of the original theory.

In the split gauge a line is either the holomorphic propagator between cohomology components or the contact
term q^2 h' between acyclic components.  By connection.py, a contact line needs at each end a vertex with a
second leg that is not a cohomology leg; so contact lines occur only in closed loops made of contact lines
(and possibly the heat-kernel line), each vertex of the loop having one cohomology leg.
Here: the numerators of these loops with m = 1, 2, 3 vertices, with the full cubic vertices of the original
theory (stage 12), cohomology legs projected by Pi, at numerical momenta:
   all lines contact;  or one line the heat kernel (BV Laplacian) and the others contact.
"""
import sys, os, json, time, itertools
from fan_original import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def setup(m, cp, ds, g_antichiral=Fr(1)):
    P = [MOM[0], MOM[1]]
    K1 = MOM[2]
    if m == 1:
        # one vertex with legs (p = 0 is excluded: use a tadpole with external momentum 0 replaced by the pair k, -k and a leg of momentum 0)
        raise NotImplementedError
    if m == 2:
        p1 = P[0]; p2 = neg4(p1); k = K1; kp = add4(k, p1)
        col = {p1: (1, 2), k: (2, 3), kp: (1, 3)}
        verts = [[p1, k, neg4(kp)], [p2, neg4(k), kp]]
        lines, ext = [k, kp], [p1, p2]
    if m == 3:
        p1, p2 = P; p3 = neg4(add4(p1, p2)); k1 = K1; k2 = add4(k1, p2); k3 = add4(k1, neg4(p1))
        col = {p1: (1, 2), p2: (2, 3), p3: (3, 1), k1: (4, 2), k2: (4, 3), k3: (4, 1)}
        verts = [[p1, neg4(k1), k3], [p2, neg4(k2), k1], [p3, neg4(k3), k2]]
        lines, ext = [k1, k2, k3], [p1, p2, p3]
    col.update({neg4(q): (j, i) for q, (i, j) in list(col.items())})
    md = NumModes(col, NP, PARP, NFP)
    S = md.S

    def lifted(key, modes):
        T = {}
        for q in modes:
            base = md.idx[q] * NP
            for name, idxs in BLOCKS:
                for j, colj in at(ds[name][key], q).items():
                    if colj:
                        T[base + idxs[j]] = {base + idxs[i]: cf for i, cf in colj.items()}
        return T
    U = {g: {} for g in range(S.n)}
    for q in col:
        base = md.idx[q] * NP
        if q in ext:
            for g, c_ in lifted("Pi", [q]).items():
                U[g] = c_
        else:
            for A in range(NP):
                U[base + A] = {base + A: gq(1)}
    Pi = S.automorphism(U)
    Iv = []
    for triple in verts:
        md.active = triple + [neg4(q) for q in triple]
        dat = build(md)
        S3g = gauge_fix(S, total_cubic(S, dat, cp, 0, g_antichiral), dat["Psi"])
        want = sorted(md.idx[q] for q in triple)
        Iv.append(Pi({mono: cf for mono, cf in S3g.items() if sorted(g // NP for g in mono) == want}))
    md.active = list(md.modes)
    ops = []
    for q in lines:
        modes = {md.idx[q], md.idx[neg4(q)]}
        Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
        D0 = Se.laplacian(1)
        DG = S.derivation(lifted("hp", [q, neg4(q)]), 1)
        ops.append((D0, (lambda D0, DG: (lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))))(D0, DG)))
    return md, S, Iv, ops


def loop(S, Iv, ops, marked):
    """the vertices multiplied one after the other, each line contracted as soon as both its ends are present:
    contact (h') or, for the marked line, the BV Laplacian.  Lines: m = 2: both join v_1, v_2;
    m = 3: line 1 joins v_1, v_2, line 2 joins v_2, v_3, line 3 joins v_3, v_1."""
    apply = lambda F, i: (ops[i][0](F) if i == marked else ops[i][1](F))
    F = S.mul(Iv[0], Iv[1])
    if len(Iv) == 2:
        F = apply(apply(F, 0), 1) if F else {}
    else:
        F = apply(F, 0)
        F = S.mul(F, Iv[2]) if F else {}
        F = apply(apply(F, 1), 2) if F else {}
    return {m_: c for m_, c in F.items() if c}


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    for m in (2, 3):
        md, S, Iv, ops = setup(m, cp, ds)
        res = {}
        for marked in [None] + list(range(m)):
            W = loop(S, Iv, ops, marked)
            res["all lines contact" if marked is None else f"heat kernel on line {marked + 1}, the others contact"] = len(W)
        log[f"loop of {m} vertices: vertex sizes after projection of the cohomology leg"] = [len(v) for v in Iv]
        log[f"loop of {m} vertices: number of non-zero terms of the numerator"] = res
        print(m, [len(v) for v in Iv], res, f"[{time.time() - t0:.0f}s]", flush=True)
    log["all closed loops of contact lines with two and three vertices vanish identically"] = all(
        all(v == 0 for v in log[k].values()) for k in log if "non-zero terms" in k)
    print(list(log.items())[-1])
    json.dump(log, open(os.path.join(OUTDIR, "acyclic_loops.json"), "w"), indent=1, default=str)
