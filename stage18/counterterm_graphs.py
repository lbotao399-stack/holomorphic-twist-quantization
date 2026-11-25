"""Stage 18: one-loop graphs of the ORIGINAL theory in the split gauge with UNPROJECTED external legs -- the graphs
that need counterterms -- and the leg structure of their numerators.

Claim (N): in every graph, each vertex that carries an acyclic leg also carries an acyclic leg that does not propagate
(a non-contact acyclic component); in a graph without heat-kernel line such a leg is external.  Hence every
counterterm (singular part of such graphs) contains at least one external non-propagating acyclic leg, and vanishes
when the legs at those vertices are projected to cohomology.

Checked here on the numerators, pointwise in the loop momentum (numerical momenta), for
  bubble   : two vertices, one contact line + one holomorphic line, external legs e1 (at v1), e2 (at v2)
  triangle : three vertices, one contact line (v1-v2) + two holomorphic lines, external legs e1, e2, e3
For each: the numerator is not identically zero (so the graph is real), the coordinates that occur on the external
legs of the contact-line vertices are non-contact types, and projecting such a leg to cohomology gives zero.
"""
import sys, os, json, itertools, time
from contact_cases import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))
CT = set(json.load(open(os.path.join(OUTDIR, "contact_types.json")))["contact types"])


def hol_op(md, S, ds, q):
    modes = {md.idx[q], md.idx[neg4(q)]}
    Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
    D0 = Se.laplacian(1)
    DG = S.derivation(lifted(md, ds, "GH", [q, neg4(q)]), 1)
    return lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))


def ext_names(md, F, mode):
    return sorted({ALLNAMES[g % NP] for m_ in F for g in m_ if md.modes[g // NP] == mode})


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    # ---------------- bubble: v1 (e1 = p, k, m), v2 (e2 = -p, -k, -m), m = -p - k; colours chain (1,2)(2,3)(3,1)
    #                  contact line on m, holomorphic line on k
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    v1 = vertex(md, S, [p, k, m], cp, 0, Fr(1))
    v2 = vertex(md, S, [neg4(p), neg4(k), neg4(m)], cp, 0, Fr(1))
    log["bubble: vertex sizes"] = [len(v1), len(v2)]
    F0 = contact_op(md, S, ds, m)(S.mul(v1, v2))
    log["bubble: terms after the contact line"] = len([1 for c in F0.values() if c])
    F = hol_op(md, S, ds, k)(F0)
    F = {m_: c for m_, c in F.items() if c and all(md.modes[g // NP] in (p, neg4(p)) for g in m_)}
    P1, P2 = projector(md, ds, [p]), projector(md, ds, [neg4(p)])
    clean = lambda G: {m_: c for m_, c in G.items() if c}
    log["bubble (contact + holomorphic line): number of terms of the numerator"] = len(F)
    log["bubble: coordinates on e1"] = ext_names(md, F, p)
    log["bubble: coordinates on e2"] = ext_names(md, F, neg4(p))
    log["bubble: all external coordinates are non-contact types"] = not (set(ext_names(md, F, p)) | set(ext_names(md, F, neg4(p)))) & CT
    log["bubble: zero when e1 is projected to cohomology"] = not clean(P1(F))
    log["bubble: zero when e2 is projected to cohomology"] = not clean(P2(F))
    print({k_: v for k_, v in log.items()}, f"[{time.time() - t0:.0f}s]", flush=True)
    # ---------------- triangle: v1 (e1, a, c), v2 (e2, -a, b), v3 (e3, -b, -c); colours (1,2)(2,4)(4,1), (2,3)(3,4)(4,2), (3,1)(1,4)(4,3)
    #                    contact line on a (v1-v2), holomorphic lines on b and c
    e1, e2, a = MOM[0], MOM[1], MOM[2]
    e3 = neg4(add4(e1, e2))
    c = neg4(add4(e1, a))
    b = add4(a, neg4(e2))
    md, S = make({e1: (1, 2), e2: (2, 3), e3: (3, 1), a: (2, 4), b: (3, 4), c: (4, 1)}, cp, ds)
    w1 = vertex(md, S, [e1, a, c], cp, 0, Fr(1))
    w2 = vertex(md, S, [e2, neg4(a), b], cp, 0, Fr(1))
    w3 = vertex(md, S, [e3, neg4(b), neg4(c)], cp, 0, Fr(1))
    log["triangle: vertex sizes"] = [len(w1), len(w2), len(w3)]
    G = contact_op(md, S, ds, a)(S.mul(w1, w2))
    G = {m_: cf for m_, cf in G.items() if cf and not any(md.modes[g // NP] in (a, neg4(a)) for g in m_)}
    G = hol_op(md, S, ds, b)(S.mul(G, w3))
    G = hol_op(md, S, ds, c)(G)
    ext = {md.idx[q] for q in (e1, e2, e3)}
    G = {m_: cf for m_, cf in G.items() if cf and all(g // NP in ext for g in m_)}
    Q1, Q2, Q3 = projector(md, ds, [e1]), projector(md, ds, [e2]), projector(md, ds, [e3])
    log["triangle (one contact line, two holomorphic lines): number of terms"] = len(G)
    log["triangle: coordinates on e1, e2 (contact-line vertices)"] = [ext_names(md, G, e1), ext_names(md, G, e2)]
    log["triangle: coordinates on e3"] = ext_names(md, G, e3)
    log["triangle: external coordinates at the contact-line vertices are non-contact types"] = not (set(ext_names(md, G, e1)) | set(ext_names(md, G, e2))) & CT
    log["triangle: zero when e1 is projected"] = not clean(Q1(G))
    log["triangle: zero when e2 is projected"] = not clean(Q2(G))
    log["triangle: zero when e3 is projected (not expected)"] = not clean(Q3(G))
    for k_, v in log.items():
        print(k_, ":", v)
    json.dump(log, open(os.path.join(OUTDIR, "counterterm_graphs.json"), "w"), indent=1, default=str)
