"""Stage 18: the components of the one-loop QME obstruction of the original theory (split gauge) that could feed
into Q_n through the acyclic part of the heat kernel: exactly one external leg on a chosen acyclic coordinate y,
all other external legs projected to cohomology.

y in {lamb1^+, lamb2^+ (conjugate to the acyclic part of the gaugino letter), A1^+, A2^+ (conjugate to the gauge
field in D_a), F (conjugate to F^+), Fb^+, psi1 (conjugate to the superpotential contact legs)}, and, for
comparison, the all-cohomology component (no special leg).
Wheels with one heat-kernel line K and split propagators (holomorphic + contact) on the others:
  triangle (3 vertices); every position of K; numerators pointwise in the loop momentum.
(The bubbles with one heat-kernel line vanish for every external leg: bubble_all_legs.py.)
"""
import sys, os, json, itertools, time
from counterterm_graphs import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))

NAMEIDX = {nm: i for i, nm in enumerate(ALLNAMES)}
SPECIAL = {"lamb1^+": {NAMEIDX["lamb1^+"]: gq(1)}, "lamb2^+": {NAMEIDX["lamb2^+"]: gq(1)},
           "A1^+": {NAMEIDX["V3^+"]: gq(1), NAMEIDX["V4^+"]: II},         # the antifield combination dual to A1 = -(V3 + i V4), up to normalisation
           "A2^+": {NAMEIDX["V1^+"]: gq(1), NAMEIDX["V2^+"]: II * gq(-1)},
           "F": {NAMEIDX["F"]: gq(1)}, "Fb^+": {NAMEIDX["Fb^+"]: gq(1)}, "psi1": {NAMEIDX["psi1"]: gq(1)}}


def restrict_leg(md, S, V, mode, comb):
    """keep the terms of V whose leg at `mode` is along the coordinate combination comb (dual pairing: coefficient
    of the generator times comb weight), i.e. replace the generator g at `mode` by sum_A comb[A] [g == A]"""
    base = md.idx[mode] * NP
    U = {g: {g: gq(1)} for g in range(S.n)}
    for A in range(NP):
        U[base + A] = {base + A: comb[A]} if A in comb else {}
    return {m_: c for m_, c in S.automorphism(U)(V).items() if c}


def split_line(md, S, ds, q):
    h, c = hol_op(md, S, ds, q), contact_op(md, S, ds, q)
    return lambda p: S.add(h(p), c(p))


def heat_line(md, S, q):
    modes = {md.idx[q], md.idx[neg4(q)]}
    return Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes]).laplacian(1)


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    # bubbles: they vanish for every external leg (bubble_all_legs.py), so only triangles are computed here
    # triangle
    e1, e2, a = MOM[0], MOM[1], MOM[2]
    e3 = neg4(add4(e1, e2))
    c = neg4(add4(e1, a))
    b = add4(a, neg4(e2))
    md, S = make({e1: (1, 2), e2: (2, 3), e3: (3, 1), a: (2, 4), b: (3, 4), c: (4, 1)}, cp, ds)
    w1 = vertex(md, S, [e1, a, c], cp, 0, Fr(1))
    w2 = vertex(md, S, [e2, neg4(a), b], cp, 0, Fr(1))
    w3 = vertex(md, S, [e3, neg4(b), neg4(c)], cp, 0, Fr(1))
    from wick_join import by_mode
    contraction = by_mode(md, (a, b, c))
    ext = {md.idx[q] for q in (e1, e2, e3)}
    keep = lambda F: {mo: cf for mo, cf in F.items() if cf and all(g // NP in ext for g in mo)}
    res = {}
    for name, comb in [("cohomology only", None)] + list(SPECIAL.items()):
        cnt = {}
        for special_at in ([None] if comb is None else [e1, e2, e3]):
            P = projector(md, ds, [q for q in (e1, e2, e3) if q != special_at])
            W1, W2, W3 = P(w1), P(w2), P(w3)
            if comb is not None:
                W1 = restrict_leg(md, S, W1, special_at, comb) if special_at == e1 else W1
                W2 = restrict_leg(md, S, W2, special_at, comb) if special_at == e2 else W2
                W3 = restrict_leg(md, S, W3, special_at, comb) if special_at == e3 else W3
            for K_on in (a, b, c):
                ops = {q: (heat_line(md, S, q) if q == K_on else split_line(md, S, ds, q)) for q in (a, b, c)}
                F = contraction.join(W1, W2, [(a, ops[a])])
                F = {mo: cf for mo, cf in F.items() if cf and not any(md.modes[g // NP] in (a, neg4(a)) for g in mo)}
                F = keep(contraction.join(F, W3, [(b, ops[b]), (c, ops[c])]))
                cnt[f"special leg at {['v1', 'v2', 'v3'][[e1, e2, e3].index(special_at)] if special_at is not None else '-'}, K on {'abc'[[a, b, c].index(K_on)]}"] = len(F)
        res[name] = cnt
        print("triangle", name, cnt, f"[{time.time() - t0:.0f}s]", flush=True)
    log["triangle: number of terms of the numerator"] = res
    json.dump(log, open(os.path.join(OUTDIR, "obstruction_components.json"), "w"), indent=1, default=str)
