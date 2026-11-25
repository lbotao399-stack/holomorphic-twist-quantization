"""Stage 3: the Wess-Zumino model end to end, checked on momentum modes.

  C1  vertices fixed by Q_s-invariance
  C2  restriction to the holomorphic fields: chiral vertex -> 0, antichiral
      vertex -> a constant-coefficient cubic in the gamma coordinates only
  C3  no acyclic contraction survives restriction (tree and one loop)
  C4  at g = 0 nothing contracts: in the physical gauge, in the split gauge,
      and for the ds-component G_phys G_split of the path between them
  C5  the reduced theory has no diagrams either
  C6  coupling multiplet: chiral vertex = Q_s(Lambda), and the one-loop
      two-point integrand obeys  d/dg W_1 = Q_s Lambda_1
"""
import json, time
from setup3 import *

FLD = dict(phi=0, psi1=1, psi2=2, F=3, phib=4, psib1=5, psib2=6, Fb=7)
GAMMA, BETA = (0, 1, 2, 4), (3, 5, 6, 7)        # positions in the minimal basis of stage 1
log = {}


def chain(P, K, d):
    Lm = tuple(a + b for a, b in zip(K, P))
    modes = [P, neg(P), K, neg(K), Lm, neg(Lm)]
    internal = [K, neg(K), Lm, neg(Lm)]
    S, idx = mode_space(d, modes)
    n = d["n"]
    g = lambda name, m: idx[m] * n + FLD[name]
    triples = [(a, b, c) for a in modes for b in modes for c in modes
               if all(a[i] + b[i] + c[i] == 0 for i in range(4))]
    plus = [t for t in triples if sorted(t) == sorted((P, K, neg(Lm)))]
    minus = [t for t in triples if sorted(t) == sorted((neg(P), neg(K), Lm))]

    def vertex(names, signs, tri):
        out = {}
        for nm, sg in zip(names, signs):
            for tr in tri:
                acc = {(): gq(sg)}
                for name, m in zip(nm, tr):
                    acc = S.mul(acc, {(g(name, m),): gq(1)})
                out = S.add(out, acc)
        return out

    Lf = lambda key, **kw: lift(d, key, modes, idx, **kw)
    Qtw = S.derivation(Lf("M_tw"), 1)
    D0 = S.laplacian(1)
    con = lambda D: (lambda p: S.scale(Fr(-1, 2), S.add(D(D0(p)), D0(D(p)))))
    dh = con(S.derivation(Lf("hp"), 1))
    dGH = con(S.derivation(Lf("GH"), 1))
    dG0int = con(S.derivation(Lf("G0", only=internal), 1))
    R = S.automorphism(full(S, Lf("Pi")))
    r = {}

    # ---- C1
    V1 = lambda tri: vertex([("F", "phi", "phi")], [1], tri)
    V2 = lambda tri: vertex([("phi", "psi1", "psi2"), ("phi", "psi2", "psi1")], [1, -1], tri)
    V1b = lambda tri: vertex([("Fb", "phib", "phib")], [1], tri)
    V2b = lambda tri: vertex([("phib", "psib1", "psib2"), ("phib", "psib2", "psib1")], [1, -1], tri)

    def ratio(A, B):
        XA, XB = Qtw(A), Qtw(B)
        m = next(iter(XB))
        a = gq(0) - XA.get(m, gq(0)) / XB[m]
        return a if not S.add(XA, S.scale(a, XB)) else None
    a2, b2 = ratio(V1(triples), V2(triples)), ratio(V1b(triples), V2b(triples))
    assert a2 is not None and b2 is not None
    V = lambda tri: S.add(V1(tri), S.scale(a2, V2(tri)))        # chiral vertex  (coefficient g)
    Vb = lambda tri: S.add(V1b(tri), S.scale(b2, V2b(tri)))     # antichiral vertex (coefficient gbar)
    r["C1 vertices Q_s-invariant with (a2, b2)"] = f"({a2!r}, {b2!r})"
    GC, GCB = Fr(2, 3), Fr(5, 7)
    I3 = S.add(S.scale(GC, V(triples)), S.scale(GCB, Vb(triples)))

    # ---- C2
    r["C2 restriction kills the chiral vertex: R(V) = 0"] = not R(V(triples))
    RVb = R(Vb(triples))
    r["C2 restricted antichiral vertex is nonzero and Q_tw-closed"] = bool(RVb) and not Qtw(RVb)
    # express R(Vb) in the minimal coordinates eta_a(mode)
    nh = d["DH"].shape[0]
    SH = Space([dg % 2 for dg in d["hdeg"]] * len(modes), [])
    pip = {m: at(d["pip"], m) for m in modes}
    red = {}
    for mono, c in Vb(triples).items():
        acc = {(): c}
        for gen in mono:
            mi, I_ = divmod(gen, n)
            col = pip[modes[mi]].get(I_, {})
            acc = SH.mul(acc, {(mi * nh + a,): v for a, v in col.items()})
            if not acc:
                break
        red = SH.add(red, acc)
    r["C2 it involves the gamma coordinates only"] = all(gen % nh in GAMMA for mono in red for gen in mono)
    shape = {}
    for mono, c in red.items():
        key = tuple(sorted(gen % nh for gen in mono))
        shape.setdefault(key, set()).add(repr(c))
    r["C2 coefficients by component type"] = {str(k): sorted(v) for k, v in shape.items()}

    # ---- C3
    II = S.mul(I3, I3)
    t1 = dh(II)
    r["C3 an acyclic contraction exists before restriction (the |W'|^2 term)"] = bool(t1)
    r["C3 tree level: R d_h'(I3 I3) = 0"] = not R(t1)
    r["C3 one loop: R d_h' d_h'(I3 I3) = 0"] = not R(dh(t1))

    # ---- C5
    r["C5 reduced vertex: Delta = 0, bracket with itself = 0, no dbar^* contraction"] = (
        not D0(RVb) and not S.bracket(D0)(RVb, RVb) and not dGH(S.mul(RVb, RVb)))

    # ---- C6
    U = lambda tri: vertex([("phi", "phi", "psi1")], [1], tri)
    XU, Vt = Qtw(U(triples)), V(triples)
    m0 = next(iter(XU))
    c = Vt.get(m0, gq(0)) / XU[m0]
    r["C6 chiral vertex = c Q_s(phi phi psi_1), c"] = repr(c) if not S.sub(Vt, S.scale(c, XU)) else "FAILS"
    lhs = dG0int(dG0int(S.mul(V(plus), Vb(minus))))
    lam = dG0int(dG0int(S.mul(U(plus), Vb(minus))))
    r["C6 one-loop integrands nonzero"] = bool(lhs) and bool(lam)
    r["C6 one loop: d/dg W_1 = Q_s Lambda_1 (integrand, exact)"] = not S.sub(lhs, S.scale(c, Qtw(lam)))
    # antichiral-only theory has no contraction at all in the physical gauge (g = 0)
    r["C4 g=0, physical gauge: no contraction between antichiral vertices"] = not dG0int(S.mul(Vb(plus), Vb(minus)))
    r["C4 g=0, split gauge: no acyclic contraction between antichiral vertices"] = not dh(S.mul(Vb(triples), Vb(triples)))
    return r


def two_mode_checks(d):
    """statements about which pairs of antichiral legs any propagator can join"""
    MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))
    modes = [MOM, neg(MOM)]
    S, idx = mode_space(d, modes)
    n = d["n"]
    D0 = S.laplacian(1)
    con = lambda D: (lambda p: S.scale(Fr(-1, 2), S.add(D(D0(p)), D0(D(p)))))
    d["G0G1"] = ex(d["G0"] * d["Gsplit"])
    ops = {"physical gauge G_phys": con(S.derivation(lift(d, "G0", modes, idx), 1)),
           "split gauge G_split": con(S.derivation(lift(d, "Gsplit", modes, idx), 1))}
    DT = S.derivation(lift(d, "G0G1", modes, idx), 0)
    ops["ds-component G_phys G_split of the path"] = lambda p: S.sub(DT(D0(p)), D0(DT(p)))
    anti = [idx[m] * n + FLD[f] for m in modes for f in ("phib", "psib1", "psib2", "Fb")]
    quad = []
    for i, a in enumerate(anti):
        for b in anti[i:]:
            if a == b and S.par[a]:
                continue
            quad.append({tuple(sorted((a, b))): gq(1)})
    r = {f"C4 {k}: no pair of antichiral legs is contracted": all(not op(p) for p in quad) for k, op in ops.items()}
    FbF = {tuple(sorted((idx[MOM] * n + FLD["Fb"], idx[neg(MOM)] * n + FLD["F"]))): gq(1)}
    r["(info) split gauge does contract Fb with F"] = bool(ops["split gauge G_split"](FbF))
    return r


if __name__ == "__main__":
    t0 = time.time()
    d = split_data("chiral")
    P1, K1 = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    P2, K2 = (Fr(-3, 4), Fr(2, 5), Fr(1, 6), Fr(5, 3)), (Fr(1, 9), Fr(7, 2), Fr(-2, 3), Fr(4, 5))
    ra, rb = chain(P1, K1, d), chain(P2, K2, d)
    ra["C2 reduced vertex has the same constant coefficients at a second momentum set"] = (
        ra["C2 coefficients by component type"] == rb["C2 coefficients by component type"])
    ra["all checks repeat at the second momentum set"] = all(
        ra[k] == rb[k] for k in rb if k != "C2 coefficients by component type")
    ra.update(two_mode_checks(d))
    log["wess-zumino"] = ra
    for k, v in ra.items():
        print(f"   {k:78s} {v}")
    json.dump(log, open("check_wz_chain.json", "w"), indent=1)
    print(f"\n{time.time()-t0:.1f}s")
