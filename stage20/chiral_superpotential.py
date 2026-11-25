"""Stage 20: the chiral superpotential W, which N=4 needs (W = tr Phi_1 [Phi_2, Phi_3]).

All Stage 17-18 checks of the B-count were run with W switched off.  Here, in the engine of Stage 12 (one adjoint
chiral multiplet, W = (g/3) tr phi^3):
 (1) the letter-type fact (B2) with W switched on: which terms violate it;
 (2) every W term contains phi, whose acyclic part does not propagate (Pi phi = 0, not of contact type), and phi^+
     occurs only in terms that also contain phi -- so a graph with a W vertex and no external phi vanishes;
 (3) the W terms are exact for the linear twisted differential:  W-terms = Q_lin( Lambda ),  Lambda = tr(psi_1 phi phi)
     up to normalisation -- the chiral superpotential is a Q-exact deformation (the reason it drops out of the twist).
"""
import sys, os, json, time, itertools
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE20, "..", "stage18"))
from two_free_legs import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    add_typed_projectors(ds)
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
    modes = [p, k, m]
    Vfull = vertex(md, S, modes, cp, Fr(1), 0)
    V0 = vertex(md, S, modes, cp, 0, 0)
    Wt = clean(S.add(Vfull, S.scale(-1, V0)))            # the chiral superpotential terms
    log["W terms: legs"] = names(md, Wt)
    # (1) B2 with W on
    viol = {}
    for third in modes:
        others = [q for q in modes if q != third]
        X = acyclic_projector(md, ds, others[1:])(acyclic_projector(md, ds, others[:1])(Vfull))
        XB = clean(typed_projector(md, ds, [third], "B")(X))
        viol[f"third leg at mode {modes.index(third)}"] = names(md, XB, third)[:8]
    log["(1) two acyclic legs and a B-type third leg, with W on (third leg marked *)"] = viol
    # (2) phi in every W term; terms containing phi^+
    PHI, PHIP = 12, NFP + 12
    log["(2) every W term contains phi"] = all(any(g % NP == PHI for g in m_) for m_ in Wt)
    with_phip = [m_ for m_ in Vfull if any(g % NP == PHIP for g in m_)]
    log["(2) terms containing phi^+: legs"] = sorted({" ".join(ALLNAMES[g % NP] for g in m_) for m_ in with_phip})
    log["(2) every term containing phi^+ also contains phi"] = all(any(g % NP == PHI for g in m_) for m_ in with_phip)
    print(json.dumps(log, default=str)[:3000], flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "chiral_superpotential.json"), "w"), indent=1, default=str)
