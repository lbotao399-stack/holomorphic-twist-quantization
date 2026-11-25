"""Stage 20: settling the chiral-superpotential loops by a charge.

Charge  q'(x) = +1 for phi, psi2;  -1 for phi^+, psi2^+;  0 for the other 36 coordinates.
Checked here in the engine of Stage 12 (one adjoint chiral multiplet, W = (g/3) tr phi^3 AND Wbar switched on):
 (1) every term of the gauge-fixed cubic vertex has q' >= 0; the W terms have q' = 2;
 (2) every line of the split gauge is q'-neutral: the holomorphic line, the contact line q^2 h' and the heat
     kernel join only legs whose charges add to 0 (checked on all 40 x 40 pairs of coordinates);
     for comparison, the standard-gauge line G_0 is NOT neutral (it carries the physical <phi phib>);
 (3) the cohomology projector Pi has no component along phi, psi2, phi^+, psi2^+;
 (4) the free twisted action has q' in {0, 1}; its q' = 0 part acts on the four charged coordinates only as the
     two trivial pairs  phi -> psi2,  psi2^+ -> phi^+  (used for the acyclicity of the sector q' >= 1);
 (5) an explicit graph: the one-loop bubbles with one W vertex, all lines split-gauge or one heat-kernel line,
     every external leg free -- every output term has q' >= 2.
"""
import sys, os, json, time, itertools
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE20, "..", "stage18"))
from two_free_legs import *
from obstruction_components import split_line, heat_line
OUTDIR = os.path.dirname(os.path.abspath(__file__))

QC = {12: 1, 14: 1, 32: -1, 34: -1}
charge = lambda mono: sum(QC.get(g % NP, 0) for g in mono)


def std_op(md, S, ds, q):
    modes = {md.idx[q], md.idx[neg4(q)]}
    Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])
    D0 = Se.laplacian(1)
    DG = S.derivation(lifted(md, ds, "G0", [q, neg4(q)]), 1)
    return lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))


def line_pairs(md, S, op, q):
    a0, b0 = md.idx[q] * NP, md.idx[neg4(q)] * NP
    out = []
    for A in range(NP):
        for B in range(NP):
            r = op({tuple(sorted((a0 + A, b0 + B))): gq(1)})
            if r:
                out.append((ALLNAMES[A], ALLNAMES[B], QC.get(A, 0) + QC.get(B, 0)))
    return out


if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    modes = [p, k, m]
    # (1) vertex charges, W and Wbar on
    Vfull = vertex(md, S, modes, cp, Fr(1), Fr(1))
    Vno = vertex(md, S, modes, cp, 0, Fr(1))
    Wt = clean(S.add(Vfull, S.scale(-1, Vno)))
    ch = {}
    for mono in Vfull:
        ch.setdefault(charge(mono), set()).add(" ".join(sorted(ALLNAMES[g % NP] for g in mono)))
    log["(1) number of vertex terms (W, Wbar on)"] = len(Vfull)
    log["(1) charges occurring"] = sorted(ch)
    log["(1) minimum charge"] = min(ch)
    log["(1) charge of every W term"] = sorted({charge(mono) for mono in Wt})
    log["(1) leg types with charge > 0"] = {c_: sorted(v) for c_, v in ch.items() if c_ > 0}
    log["(1) charge-0 leg types containing a charged coordinate"] = sorted(
        t for t in ch.get(0, ()) if any(n in t.split() for n in ("phi", "psi2", "phi^+", "psi2^+")))
    print(json.dumps(log, default=str)[:2500], flush=True)
    # (2) lines
    lines = {"split gauge (holomorphic + contact)": split_line(md, S, ds, p), "heat kernel": heat_line(md, S, p),
             "standard gauge G0 (comparison)": std_op(md, S, ds, p)}
    for nm, op in lines.items():
        prs = line_pairs(md, S, op, p)
        log[f"(2) {nm}: number of joined coordinate pairs"] = len(prs)
        log[f"(2) {nm}: non-neutral pairs"] = sorted({(a, b, c_) for a, b, c_ in prs if c_})
        log[f"(2) {nm}: pairs with a charged coordinate"] = sorted({(a, b, c_) for a, b, c_ in prs
                                                                   if QC.get(ALLNAMES.index(a), 0) or QC.get(ALLNAMES.index(b), 0)})
        print(nm, len(prs), time.time() - t0, flush=True)
    # (3) Pi on the charged coordinates
    Pi = at(ds["chiral"]["Pi"], p)
    loc = {0: "phi", 2: "psi2", 8: "phi^+", 10: "psi2^+"}
    log["(3) Pi has a component along a charged coordinate"] = any(
        (j in loc and col) or any(i in loc for i in col) for j, col in Pi.items())
    # (4) free action
    md.active = [p, neg4(p)]
    dat = build(md)
    md.active = list(md.modes)
    S2 = dat["S2"]
    fch = {}
    for mono in S2:
        fch.setdefault(charge(mono), set()).add(" ".join(sorted(ALLNAMES[g % NP] for g in mono)))
    log["(4) charges in the free action"] = sorted(fch)
    log["(4) free-action terms with a charged coordinate: charge -> leg types"] = {
        c_: sorted(t for t in v if any(n in t.split() for n in ("phi", "psi2", "phi^+", "psi2^+"))) for c_, v in fch.items()}
    S20 = {mo: c_ for mo, c_ in S2.items() if charge(mo) == 0}
    Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in {md.idx[p], md.idx[neg4(p)]}])
    br = Se.bracket(Se.laplacian(1))
    Q0 = {}
    for A, nm in [(12, "phi"), (14, "psi2"), (32, "phi^+"), (34, "psi2^+")]:
        g = md.idx[p] * NP + A
        r = br(S20, {(g,): gq(1)})
        Q0[nm] = sorted({ALLNAMES[h % NP] for mo in r for h in mo})
    log["(4) Q^(0) on the charged coordinates (coordinates in the image)"] = Q0
    print(json.dumps({k_: v for k_, v in log.items() if k_.startswith("(3)") or k_.startswith("(4)")}, default=str)[:2500], flush=True)
    # (5) bubbles with one W vertex: v1 = W part at (p, k, m), v2 = full vertex at (-p, -k, -m); lines on k and m
    md2, S_ = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    v1 = clean(S_.add(vertex(md2, S_, modes, cp, Fr(1), Fr(1)), S_.scale(-1, vertex(md2, S_, modes, cp, 0, Fr(1)))))
    v2 = vertex(md2, S_, [neg4(q) for q in modes], cp, Fr(1), Fr(1))
    prod = S_.mul(v1, v2)
    res = {}
    for nm, (lk, lm) in {"split-split": (split_line(md2, S_, ds, k), split_line(md2, S_, ds, m)),
                         "heat on k": (heat_line(md2, S_, k), split_line(md2, S_, ds, m)),
                         "heat on m": (split_line(md2, S_, ds, k), heat_line(md2, S_, m))}.items():
        out = clean(lk(lm(prod)))
        res[nm] = {"terms": len(out), "charges": sorted({charge(mo) for mo in out}),
                   "leg types": sorted({" ".join(sorted(ALLNAMES[g % NP] for g in mo)) for mo in out})[:12]}
    log["(5) one-loop bubbles with one W vertex, external legs free"] = res
    log["time (s)"] = round(time.time() - t0, 1)
    print(json.dumps(log["(5) one-loop bubbles with one W vertex, external legs free"], default=str)[:2000], flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "w_balance.json"), "w"), indent=1, default=str)
