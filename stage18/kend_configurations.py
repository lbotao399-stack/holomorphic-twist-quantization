"""Stage 18: the local configurations at the two ends of the marked (heat-kernel) edge that control the obstruction
to the quantum master equation at EVERY loop order, for the components with all external legs on cohomology
except at most one free leg.

In a graph of the obstruction (one marked edge K, split propagators elsewhere, bare vertices), with external legs on
cohomology except one free leg F, every leg sits on: a holomorphic line or a cohomology leg (projected, P), a contact
line (C), the marked edge (K), or F.  By (T), (3), (A), (Q) a vertex with a contact leg, or with an acyclic leg on K
or F, is zero unless it touches K, carries F, or is a superpotential vertex whose contact partner then touches K or F.
So everything outside the ends of K, the vertex of F and the superpotential satellites is holomorphic, and the
non-holomorphic part of the graph is one of the local pieces below, whatever the loop order:
  A  v(a, b; K) --K-- w(K; c, d), legs a..d projected or one of them free          [compare with K_coh]
  B  v(a; K, C) --K and contact-- w(K, C; d)  (bubble), a, d projected or one free [no holomorphic analogue]
  C  as A, with v's leg b on a contact line to a superpotential satellite (phib, phib projected)
  E  as A, with v's leg b on a contact line to a vertex u(C, F, P) carrying the free leg
For A the check is: full kernel = kernel restricted to cohomology (K_coh = (Pi x Pi) K), and, when a leg is free,
the acyclic part of the free leg gives nothing beyond the superpotential terms listed.  For B, C, E: zero.
Vertices: the full gauge-fixed cubic vertex of the original theory (468 terms), every species summed.
"""
import sys, os, json, time
from counterterm_graphs import *
from obstruction_components import heat_line
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def clean(F):
    return {m_: c for m_, c in F.items() if c}


def keep(md, F, modes):
    ext = {md.idx[q] for q in modes}
    return {m_: c for m_, c in F.items() if c and all(g // NP in ext for g in m_)}


def names(md, F, mode=None):
    out = set()
    for m_ in F:
        out.add(" ".join(ALLNAMES[g % NP] + ("*" if mode is not None and md.modes[g // NP] == mode else "") for g in m_))
    return sorted(out)


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    for gb, tag in ((0, "no superpotential"), (Fr(1), "with superpotential")):
        res = {}
        # ---------------- A
        a, b, c = MOM[0], MOM[1], MOM[2]
        k = neg4(add4(a, b))
        d = add4(k, neg4(c))
        md, S = make({a: (1, 2), b: (2, 3), k: (3, 1), c: (3, 4), d: (4, 1)}, cp, ds)
        v = vertex(md, S, [a, b, k], cp, 0, gb)
        w = vertex(md, S, [neg4(k), c, d], cp, 0, gb)
        D0 = heat_line(md, S, k)
        Pk = projector(md, ds, [k, neg4(k)])
        for free in (None, a, b, c, d):
            P = projector(md, ds, [q for q in (a, b, c, d) if q != free])
            pv, pw = P(v), P(w)
            full = keep(md, D0(S.mul(pv, pw)), [a, b, c, d])
            coh = keep(md, D0(S.mul(Pk(pv), Pk(pw))), [a, b, c, d])      # K_coh = (Pi x Pi) K, projected vertex by vertex
            kac = clean(S.add(full, S.scale(-1, coh)))
            entry = {"terms (full kernel)": len(full), "terms (kernel on cohomology)": len(coh), "K_ac part: terms": len(kac)}
            if free is not None:
                Pf = projector(md, ds, [free])
                fac = clean(S.add(coh, S.scale(-1, Pf(coh))))
                entry["acyclic part of the free leg (K_coh): terms"] = len(fac)
                entry["acyclic part of the free leg: legs (free marked *)"] = names(md, fac, free)[:12]
            lab = "A, free leg " + ("none" if free is None else "abcd"[[a, b, c, d].index(free)])
            res[lab] = entry
            print(tag, lab, entry, f"[{time.time() - t0:.0f}s]", flush=True)
        # ---------------- B (bubble: contact on b, marked edge on k, d = -a)
        a, b = MOM[0], MOM[1]
        k = neg4(add4(a, b))
        dd = neg4(a)
        md, S = make({a: (1, 2), b: (2, 3), k: (3, 1)}, cp, ds)
        v = vertex(md, S, [a, b, k], cp, 0, gb)
        w = vertex(md, S, [neg4(k), neg4(b), dd], cp, 0, gb)
        D0 = heat_line(md, S, k)
        cl = contact_op(md, S, ds, b)
        for free in (None, a, dd):
            P = projector(md, ds, [q for q in (a, dd) if q != free])
            F = keep(md, D0(cl(S.mul(P(v), P(w)))), [a, dd])
            lab = "B, free leg " + ("none" if free is None else ("a" if free == a else "d"))
            res[lab] = {"terms": len(F)}
            print(tag, lab, res[lab], f"[{time.time() - t0:.0f}s]", flush=True)
        # ---------------- C (superpotential satellite on b) and E (free-leg vertex on b)
        s1, s2, a, c = MOM[0], MOM[1], MOM[2], MOM[3]
        t = neg4(add4(s1, s2))
        b = neg4(t)
        k = neg4(add4(a, b))
        d = add4(k, neg4(c))
        md, S = make({s1: (2, 5), s2: (5, 3), t: (3, 2), a: (1, 2), k: (3, 1), c: (3, 4), d: (4, 1)}, cp, ds)
        sat = vertex(md, S, [s1, s2, t], cp, 0, gb)
        v = vertex(md, S, [a, b, k], cp, 0, gb)
        w = vertex(md, S, [neg4(k), c, d], cp, 0, gb)
        D0 = heat_line(md, S, k)
        cl = contact_op(md, S, ds, t)
        if gb:
            Wbar = clean(S.add(sat, S.scale(-1, vertex(md, S, [s1, s2, t], cp, 0, 0))))
            for free in (None, a, c, d):
                P = projector(md, ds, [q for q in (s1, s2, a, c, d) if q != free])
                F = cl(S.mul(P(Wbar), P(v)))
                F = {m_: x for m_, x in F.items() if x and not any(md.modes[g // NP] in (t, b) for g in m_)}
                F = keep(md, D0(S.mul(F, P(w))), [s1, s2, a, c, d])
                lab = "C, free leg " + ("none" if free is None else "acd"[[a, c, d].index(free)])
                res[lab] = {"terms": len(F), "legs": names(md, F, free)[:12]}
                print(tag, lab, res[lab], f"[{time.time() - t0:.0f}s]", flush=True)
        # E: u = full vertex at (s1, s2, t) with s1 free, s2 projected; v, w legs projected
        P = projector(md, ds, [s2, a, c, d])
        F = cl(S.mul(P(sat), P(v)))
        F = {m_: x for m_, x in F.items() if x and not any(md.modes[g // NP] in (t, b) for g in m_)}
        F = keep(md, D0(S.mul(F, P(w))), [s1, s2, a, c, d])
        res["E, free leg on the contact partner u"] = {"terms": len(F), "legs": names(md, F, s1)[:12]}
        print(tag, "E", res["E, free leg on the contact partner u"], f"[{time.time() - t0:.0f}s]", flush=True)
        log[tag] = res
    json.dump(log, open(os.path.join(OUTDIR, "kend_configurations.json"), "w"), indent=1, default=str)
