"""Stage 18: the one-loop bubble of the original theory with UNPROJECTED external legs, split gauge vs standard gauge.
Lines: one heat-kernel line K and one propagator line (holomorphic part, contact part, or the standard gauge G_0),
both assignments of K to the two lines; numerators pointwise in the loop momentum (numerical momenta)."""
import sys, os, json, time
from counterterm_graphs import *
from obstruction_components import heat_line
OUTDIR = os.path.dirname(os.path.abspath(__file__))
if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    v1 = vertex(md, S, [p, k, m], cp, 0, Fr(1))
    v2 = vertex(md, S, [neg4(p), neg4(k), neg4(m)], cp, 0, Fr(1))
    ext = {md.idx[p], md.idx[neg4(p)]}
    cnt = lambda F: len([1 for mo, c in F.items() if c and all(g // NP in ext for g in mo)])

    def std(q):
        modes = {md.idx[q], md.idx[neg4(q)]}
        Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
        D0 = Se.laplacian(1)
        DG = S.derivation(lifted(md, ds, "G0", [q, neg4(q)]), 1)
        return lambda pp: S.scale(Fr(-1, 2), S.add(DG(D0(pp)), D0(DG(pp))))
    V = S.mul(v1, v2)
    for K_on, P_on in ((k, m), (m, k)):
        lab = f"K on {'k' if K_on == k else 'm'}"
        KV = heat_line(md, S, K_on)(V)
        log[f"{lab}, holomorphic part on the other line"] = cnt(hol_op(md, S, ds, P_on)(KV))
        log[f"{lab}, contact part on the other line"] = cnt(contact_op(md, S, ds, P_on)(KV))
        log[f"{lab}, standard gauge G_0 on the other line"] = cnt(std(P_on)(KV))
        print(lab, {k_: v for k_, v in log.items() if k_.startswith(lab)}, f"[{time.time() - t0:.0f}s]", flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "bubble_all_legs.json"), "w"), indent=1)
