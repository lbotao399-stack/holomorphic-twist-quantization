"""Stage 20: the one-loop bubble and triangle with one heat-kernel line, all external legs free, split gauge, with the
chiral superpotential W switched ON (and the antichiral one), to compare with stage18/bubble_all_legs.py and
triangle_all_legs.py (W off)."""
import sys, os, json, time
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE20, "..", "stage18"))
from counterterm_graphs import *
from obstruction_components import heat_line, split_line
OUTDIR = os.path.dirname(os.path.abspath(__file__))
if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    v1 = vertex(md, S, [p, k, m], cp, Fr(1), Fr(1))
    v2 = vertex(md, S, [neg4(p), neg4(k), neg4(m)], cp, Fr(1), Fr(1))
    ext = {md.idx[p], md.idx[neg4(p)]}
    cnt = lambda F: len([1 for mo, c in F.items() if c and all(g // NP in ext for g in mo)])
    V = S.mul(v1, v2)
    for K_on, P_on in ((k, m), (m, k)):
        log[f"bubble, K on {'k' if K_on == k else 'm'}, split propagator on the other line"] = cnt(split_line(md, S, ds, P_on)(heat_line(md, S, K_on)(V)))
    print(log, f"[{time.time() - t0:.0f}s]", flush=True)
    e1, e2, a = MOM[0], MOM[1], MOM[2]
    e3 = neg4(add4(e1, e2)); c = neg4(add4(e1, a)); b = add4(a, neg4(e2))
    md, S = make({e1: (1, 2), e2: (2, 3), e3: (3, 1), a: (2, 4), b: (3, 4), c: (4, 1)}, cp, ds)
    w1 = vertex(md, S, [e1, a, c], cp, Fr(1), Fr(1)); w2 = vertex(md, S, [e2, neg4(a), b], cp, Fr(1), Fr(1)); w3 = vertex(md, S, [e3, neg4(b), neg4(c)], cp, Fr(1), Fr(1))
    ext = {md.idx[q] for q in (e1, e2, e3)}
    for K_on in (a, b, c):
        ops = {q: (heat_line(md, S, q) if q == K_on else split_line(md, S, ds, q)) for q in (a, b, c)}
        F = ops[a](S.mul(w1, w2))
        F = {mo: cf for mo, cf in F.items() if cf and not any(md.modes[g // NP] in (a, neg4(a)) for g in mo)}
        F = ops[c](ops[b](S.mul(F, w3)))
        F = {mo: cf for mo, cf in F.items() if cf and all(g // NP in ext for g in mo)}
        log[f"triangle, K on {'abc'[[a, b, c].index(K_on)]}"] = len(F)
        if F:
            log[f"triangle, K on {'abc'[[a, b, c].index(K_on)]}: legs (first 20)"] = sorted({" ".join(ALLNAMES[g % NP] for g in mo) for mo in F})[:20]
        print(log, f"[{time.time() - t0:.0f}s]", flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "wheels_with_W.json"), "w"), indent=1)
