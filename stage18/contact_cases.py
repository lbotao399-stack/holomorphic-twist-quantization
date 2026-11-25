"""Stage 18: the local configurations of contact lines that can survive in a graph of Q_n (split gauge).

Facts used (checked here or in stage 17):
  (T) every term of the cubic vertex has at most one leg of contact type   (contact_types.py)
  (S) side conditions: p h' = 0, h' iota = 0, h'^2 = 0                    (checked here, numerically at a mode)
  (3) I(Pi a, Pi b, (1-Pi) c) = 0 except phib phib Fbar, phib phib psi1^+  (stage17/connection.py)
  (A) the holomorphic gauge field has no propagator; A^+ only in A^+[A,c]  (stage17/connection.py)
In a graph of Q_n with cohomology external legs every leg sits on a holomorphic line or an external leg (projected
by Pi), on a contact line, or on the single heat-kernel line K.  By (T), (S), (3) a vertex with a contact leg is zero
unless it is a Wbar vertex or touches K.  The surviving configurations are therefore:
  case 1  the two ends of K joined also by a contact line (a bubble)            -> stage17/acyclic_loops.py: zero
  case 2  a contact line from a letter of the operator to an end of K           -> for the letters lambda-bar the
          contact line lands on A^+ (h' lambda-bar = A), and (A) kills it        -> checked here
  case 3  a contact line from a Wbar vertex to an end of K                       -> computed here: NOT zero
          (phib phib F^+ c with F^+ on K); it dies one step later, since K pairs F^+ with F and every vertex
          with F has a second, non-propagating acyclic leg (F^+ or phi)
  (Wbar-Wbar and Wbar-operator contact lines are excluded by the contact pairs for these operators.)
"""
import sys, os, json, itertools, time
HERE18 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE18, "..", "stage17"))
from fan_original import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def make(modes_cols, cp, ds):
    col = dict(modes_cols)
    col.update({neg4(q): (j, i) for q, (i, j) in list(modes_cols.items())})
    md = NumModes(col, NP, PARP, NFP)
    return md, md.S


def lifted(md, ds, key, modes):
    T = {}
    for q in modes:
        base = md.idx[q] * NP
        for name, idxs in BLOCKS:
            for j, colj in at(ds[name][key], q).items():
                if colj:
                    T[base + idxs[j]] = {base + idxs[i]: cf for i, cf in colj.items()}
    return T


def projector(md, ds, modes_proj):
    S = md.S
    U = {g: {g: gq(1)} for g in range(S.n)}
    for q in modes_proj:
        base = md.idx[q] * NP
        for g in range(base, base + NP):
            U[g] = {}
        for g, c_ in lifted(md, ds, "Pi", [q]).items():
            U[g] = c_
    return S.automorphism(U)


def vertex(md, S, triple, cp, ga, gb):
    md.active = list(triple) + [neg4(q) for q in triple]
    dat = build(md)
    V = gauge_fix(S, total_cubic(S, dat, cp, ga, gb), dat["Psi"])
    want = sorted(md.idx[q] for q in triple)
    md.active = list(md.modes)
    return {mono: cf for mono, cf in V.items() if sorted(g // NP for g in mono) == want}


def contact_op(md, S, ds, q):
    modes = {md.idx[q], md.idx[neg4(q)]}
    Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
    D0 = Se.laplacian(1)
    DG = S.derivation(lifted(md, ds, "hp", [q, neg4(q)]), 1)
    return lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    # (S) side conditions at a generic mode, as matrices on the 24 + 16 coordinates
    import sympy as sp
    from setup3 import wv
    side = {}
    for name in ("vector", "chiral"):
        d = ds[name]
        sub = wv(MOM[0])
        hp, pi, io = d["hp"].subs(sub), d["pip"].subs(sub), d["iotap"].subs(sub)
        side[name] = {"p h' = 0": sp.simplify(pi * hp) == sp.zeros(*(pi * hp).shape),
                      "h' iota = 0": sp.simplify(hp * io) == sp.zeros(*(hp * io).shape),
                      "h'^2 = 0": sp.simplify(hp * hp) == sp.zeros(*hp.shape)}
    log["(S) side conditions of the splitting at a generic momentum"] = side
    print(side, flush=True)
    # case 3: Wbar vertex (p1, p2, k) -- contact line on k -- vertex (-k, p3, p4); phib legs projected;
    #         of the two other legs one projected, one free (it would sit on K)
    p1, p2, p3 = MOM[0], MOM[1], MOM[2]
    k = neg4(add4(p1, p2))
    p4 = neg4(add4(neg4(k), p3))
    # colours: Wbar vertex (p1, p2, k) chains (1,2)(2,3)(3,1); second vertex (-k, p3, p4) chains (1,3)(3,4)(4,1)
    md, S = make({p1: (1, 2), p2: (2, 3), k: (3, 1), p3: (3, 4), p4: (4, 1)}, cp, ds)
    W = vertex(md, S, [p1, p2, k], cp, 0, Fr(1))
    Wbar_only = S.add(W, S.scale(-1, vertex(md, S, [p1, p2, k], cp, 0, 0)))      # the terms of the superpotential
    V2 = vertex(md, S, [neg4(k), p3, p4], cp, 0, Fr(1))
    cl = contact_op(md, S, ds, k)
    raw = cl(S.mul(Wbar_only, V2))
    raw = {m_: c for m_, c in raw.items() if c and not any(md.modes[g // NP] in (k, neg4(k)) for g in m_)}
    Pphib = projector(md, ds, [p1, p2])
    raw_phib = {m_: c for m_, c in cl(S.mul(Pphib(Wbar_only), V2)).items() if c and not any(md.modes[g // NP] in (k, neg4(k)) for g in m_)}
    log["case 3: sizes (superpotential terms, second vertex, contraction without projection, with the phib legs projected)"] = [len(Wbar_only), len(V2), len(raw), len(raw_phib)]
    print(log["case 3: sizes (superpotential terms, second vertex, contraction without projection, with the phib legs projected)"], flush=True)
    res3 = {}
    for free in (p3, p4):
        fixed = p4 if free == p3 else p3
        P = projector(md, ds, [p1, p2, fixed])
        F = cl(S.mul(P(Wbar_only), P(V2)))
        F = {m_: c for m_, c in F.items() if c and not any(md.modes[g // NP] in (k, neg4(k)) for g in m_)}
        names = sorted({" ".join(ALLNAMES[g % NP] + ("" if md.modes[g // NP] != free else "*") for g in m_) for m_ in F})
        res3[f"free leg at {'p3' if free == p3 else 'p4'}"] = {"number of terms": len(F), "terms (free leg marked *)": names[:20]}
    log["case 3: Wbar -- contact -- vertex, one leg left free for K"] = res3
    print(res3, flush=True)
    # case 2: h'(lambda-bar) in terms of coordinates, and the vertex terms that contain the conjugate antifields
    H = at(ds["vector"]["hp"], MOM[0])
    log["case 2: h' on lamb1, lamb2 (columns 6, 7 of the vector block)"] = {ALLNAMES[6 + j - 6]: {ALLNAMES[i]: repr(c) for i, c in H.get(j, {}).items()} for j in (6, 7)}
    for k_, v in log.items():
        print(k_, ":", v)
    json.dump(log, open(os.path.join(OUTDIR, "contact_cases.json"), "w"), indent=1, default=str)
