"""Stage 18: the obstruction components with TWO acyclic external legs (all others on cohomology), at every loop:
the local pieces at the ends of the marked edge K, and the composites that acyclic fields can source.

Letter types of the minimal basis (Stage 15, linear_map.log):
  vector  A-type (c and its forms)  h1, h4, h5, h7      B-type (b and its forms)  h0, h2, h3, h6
  chiral  A-type (gamma and forms)  h0, h1, h2, h4      B-type (beta and forms)   h3, h5, h6, h7
Pi_A = iota mask_A p, Pi_B = iota mask_B p, Pi = Pi_A + Pi_B.

 T1  single vertex, two legs acyclic, third leg on cohomology: which types occur on the third leg?
 T2  contact pair f(F1, C, x) -- f'(C, F2, y): the two-letter composite (x, y) sourced by F1 F2; does it contain
     a B-type letter?  (only composites with B-type letters can have loop corrections)
 Q2  K joins two vertices each carrying one free leg: v(a free, b, K) -- w(K, c free, d), b, d projected;
     the part of the full kernel beyond K_coh (K on acyclic fields), and its composite types
 Q4  as Q2 with v's b on a contact line to u(C, F, P) carrying the second free leg
 Q5  v(a, b->u1; K) -- w(K; c->u2, d): both ends contact-joined to vertices carrying the two free legs
"""
import sys, os, json, time
from kend_configurations import *
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))
A_TYPE = {"vector": [1, 4, 5, 7], "chiral": [0, 1, 2, 4]}


def add_typed_projectors(ds):
    for name in ("vector", "chiral"):
        d = ds[name]
        for tag, keep_ in (("A", A_TYPE[name]), ("B", [i for i in range(8) if i not in A_TYPE[name]])):
            mask = sp.zeros(8, 8)
            for i in keep_:
                mask[i, i] = 1
            d["Pi" + tag] = (d["iotap"] * mask * d["pip"]).applyfunc(sp.expand)


def typed_projector(md, ds, modes, tag):
    S = md.S
    U = {g: {g: gq(1)} for g in range(S.n)}
    for q in modes:
        base = md.idx[q] * NP
        for g in range(base, base + NP):
            U[g] = {}
        for g, c_ in lifted(md, ds, "Pi" + tag, [q]).items():
            U[g] = c_
    return S.automorphism(U)


def acyclic_projector(md, ds, modes):
    """1 - Pi on the legs at the given modes"""
    S = md.S
    P = projector(md, ds, modes)
    return lambda F: clean(S.add(F, S.scale(-1, P(F))))


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    add_typed_projectors(ds)
    gb = 0
    # ---------------- T1
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    V = vertex(md, S, [p, k, m], cp, 0, gb)
    res = {}
    for third in (p, k, m):
        others = [q for q in (p, k, m) if q != third]
        Ac = acyclic_projector(md, ds, others[:1])
        Ac2 = acyclic_projector(md, ds, others[1:])
        X = Ac2(Ac(V))
        XA = clean(typed_projector(md, ds, [third], "A")(X))
        XB = clean(typed_projector(md, ds, [third], "B")(X))
        res[f"third leg at mode {[p, k, m].index(third)}"] = {"A-type terms": len(XA), "B-type terms": len(XB),
            "B-type examples": names(md, XB, third)[:8]}
    log["T1 single vertex, two acyclic legs, third leg typed"] = res
    print("T1", res, f"[{time.time() - t0:.0f}s]", flush=True)
    # ---------------- T2 contact pair: f (e1, t, x), f' (-t, e2, y); colours f (1,2)(2,3)(3,1), f' (1,3)(3,4)(4,1)
    e1, t, x = MOM[0], MOM[1], None
    x = neg4(add4(e1, t))
    e2 = MOM[2]
    y = add4(t, neg4(e2))
    md, S = make({e1: (1, 2), t: (2, 3), x: (3, 1), e2: (3, 4), y: (4, 1)}, cp, ds)
    f = vertex(md, S, [e1, t, x], cp, 0, gb)
    g = vertex(md, S, [neg4(t), e2, y], cp, 0, gb)
    cl = contact_op(md, S, ds, t)
    Acf = acyclic_projector(md, ds, [e1, e2])
    base = cl(S.mul(f, g))
    base = {m_: c for m_, c in base.items() if c and not any(md.modes[gg // NP] in (t, neg4(t)) for gg in m_)}
    base = Acf(base)
    PA = typed_projector(md, ds, [x, y], "A")
    Pall = projector(md, ds, [x, y])
    full = clean(Pall(base))
    AA = clean(PA(base))
    diff = clean(S.add(full, S.scale(-1, AA)))
    log["T2 contact pair, both free legs acyclic: terms with x, y projected"] = len(full)
    log["T2 ... of which involve a B-type letter"] = len(diff)
    log["T2 B-type examples"] = names(md, diff)[:10]
    print("T2", len(full), len(diff), names(md, diff)[:6], f"[{time.time() - t0:.0f}s]", flush=True)
    # ---------------- Q2: v(a, b; k) -- K -- w(-k; c, d), free legs a (at v) and c (at w), b, d projected
    a, b, c = MOM[0], MOM[1], MOM[2]
    k = neg4(add4(a, b))
    d = add4(k, neg4(c))
    md, S = make({a: (1, 2), b: (2, 3), k: (3, 1), c: (3, 4), d: (4, 1)}, cp, ds)
    v = vertex(md, S, [a, b, k], cp, 0, gb)
    w = vertex(md, S, [neg4(k), c, d], cp, 0, gb)
    D0 = heat_line(md, S, k)
    Pk = projector(md, ds, [k, neg4(k)])
    res = {}
    for fv, fw in ((a, c), (a, d), (b, c), (b, d)):
        pv = projector(md, ds, [q for q in (a, b) if q != fv])(v)
        pw = projector(md, ds, [q for q in (c, d) if q != fw])(w)
        full = keep(md, D0(S.mul(pv, pw)), [a, b, c, d])
        coh = keep(md, D0(S.mul(Pk(pv), Pk(pw))), [a, b, c, d])
        kac = clean(S.add(full, S.scale(-1, coh)))
        kac_ac = acyclic_projector(md, ds, [fw])(acyclic_projector(md, ds, [fv])(kac))
        projected_legs = [q for q in (a, b, c, d) if q not in (fv, fw)]
        kacB = clean(S.add(kac_ac, S.scale(-1, typed_projector(md, ds, projected_legs, "A")(kac_ac))))
        lab = f"free at {'abcd'[[a, b, c, d].index(fv)]},{'abcd'[[a, b, c, d].index(fw)]}"
        res[lab] = {"K_ac part": len(kac), "K_ac part with both free legs acyclic": len(kac_ac),
                    "... with a B-type letter on the projected legs": len(kacB), "examples": names(md, kac_ac)[:8]}
        print("Q2", lab, res[lab], f"[{time.time() - t0:.0f}s]", flush=True)
    log["Q2 free legs at the two ends of K"] = res
    # ---------------- Q4: v's b contact-joined to u(s1 free, s2 projected); w(-k; c free, d projected)
    s1, s2, a, c = MOM[0], MOM[1], MOM[2], MOM[3]
    tt = neg4(add4(s1, s2))
    b = neg4(tt)
    k = neg4(add4(a, b))
    d = add4(k, neg4(c))
    md, S = make({s1: (2, 5), s2: (5, 3), tt: (3, 2), a: (1, 2), k: (3, 1), c: (3, 4), d: (4, 1)}, cp, ds)
    u = vertex(md, S, [s1, s2, tt], cp, 0, gb)
    v = vertex(md, S, [a, b, k], cp, 0, gb)
    w = vertex(md, S, [neg4(k), c, d], cp, 0, gb)
    D0 = heat_line(md, S, k)
    cl = contact_op(md, S, ds, tt)
    Pk = projector(md, ds, [k, neg4(k)])
    P = projector(md, ds, [s2, a, d])
    F = cl(S.mul(P(u), P(v)))
    F = {m_: x_ for m_, x_ in F.items() if x_ and not any(md.modes[gg // NP] in (tt, b) for gg in m_)}
    full = keep(md, D0(S.mul(F, P(w))), [s1, s2, a, c, d])
    coh = keep(md, D0(S.mul(Pk(F), Pk(P(w)))), [s1, s2, a, c, d])
    both_ac = acyclic_projector(md, ds, [c])(acyclic_projector(md, ds, [s1])(full))
    log["Q4 contact partner with free leg + free leg at the far end: terms"] = len(full)
    log["Q4 ... with both free legs acyclic"] = len(both_ac)
    log["Q4 examples"] = names(md, both_ac)[:8]
    print("Q4", len(full), len(both_ac), names(md, both_ac)[:6], f"[{time.time() - t0:.0f}s]", flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "two_free_legs.json"), "w"), indent=1, default=str)
    print("done", f"[{time.time() - t0:.0f}s]", flush=True)
