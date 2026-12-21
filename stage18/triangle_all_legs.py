"""Stage 18: the one-loop triangle of the original theory with UNPROJECTED external legs and one heat-kernel line --
the triangle part of the one-loop obstruction to the quantum master equation -- in the split gauge, and in the
standard gauge for comparison.  Numerators pointwise in the loop momentum (numerical momenta), every position of K."""
import sys, os, json, time
from counterterm_graphs import *
from obstruction_components import heat_line, split_line
OUTDIR = os.path.dirname(os.path.abspath(__file__))
if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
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

    def std(q):
        modes = {md.idx[q], md.idx[neg4(q)]}
        Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
        D0 = Se.laplacian(1)
        DG = S.derivation(lifted(md, ds, "G0", [q, neg4(q)]), 1)
        return lambda pp: S.scale(Fr(-1, 2), S.add(DG(D0(pp)), D0(DG(pp))))
    names = {}
    for gauge in ("split", "standard"):
        for K_on in (a, b, c):
            line = (lambda q: split_line(md, S, ds, q)) if gauge == "split" else std
            ops = {q: (heat_line(md, S, q) if q == K_on else line(q)) for q in (a, b, c)}
            F = contraction.join(w1, w2, [(a, ops[a])])
            F = {mo: cf for mo, cf in F.items() if cf and not any(md.modes[g // NP] in (a, neg4(a)) for g in mo)}
            F = contraction.join(F, w3, [(b, ops[b]), (c, ops[c])])
            F = {mo: cf for mo, cf in F.items() if cf and all(g // NP in ext for g in mo)}
            lab = f"{gauge} gauge, K on {'abc'[[a, b, c].index(K_on)]}"
            log[lab] = len(F)
            if gauge == "split" and F:
                names[lab] = sorted({" ".join(ALLNAMES[g % NP] for g in mo) for mo in F})[:30]
            print(lab, len(F), f"[{time.time() - t0:.0f}s]", flush=True)
    log["split gauge: external legs of the non-zero terms (first 30)"] = names
    json.dump(log, open(os.path.join(OUTDIR, "triangle_all_legs.json"), "w"), indent=1)
