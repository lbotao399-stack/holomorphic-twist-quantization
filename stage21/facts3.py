"""Stage 21: the structural facts of Theorems B, C and of the superpotential settlement, in the N=4 matter content
(three adjoint chiral multiplets, W = tr Phi_1[Phi_2, Phi_3], Wbar = tr Phibar_1[Phibar_2, Phibar_3]).

 (0) cubic master equation; dimension of the superpotential solution spaces
 (1) the charge chi = sum_f (#phi_f + #psi2_f - #phi_f^+ - #psi2_f^+): every vertex term >= 0, W terms = 2
 (2) lines: split gauge (holomorphic + contact) and heat kernel neutral and flavour-diagonal, on all 72 x 72 pairs;
     the standard gauge G_0 for comparison
 (3) the cohomology projector on the charged coordinates
 (T) at most one contact-type leg per vertex term (contact types read off h')
 (3') I(Pi, Pi, (1 - Pi)) = 0 except Wbar terms
 (B1), (B2) the letter-type facts of the B-count, with W off and with W on
"""
from common3 import *
import json, time, itertools

if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    log["(0) cubic master equation {S2, S3} = 0"] = ok
    fitted, fitted_ok = cme_couplings()
    assert fitted_ok and fitted == cp
    log["(0) superpotential solution spaces"] = cme_couplings.info
    ds = split3()
    add_typed_projectors(ds)
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)})
    modes = [p, k, m]
    Vall = vertex(md, S, modes, cp, Fr(1), Fr(1))
    V0 = vertex(md, S, modes, cp, 0, Fr(1))
    Vnone = vertex(md, S, modes, cp, 0, 0)
    Wt = clean(S.add(Vall, S.scale(-1, V0)))
    Wbt = clean(S.add(V0, S.scale(-1, Vnone)))
    log["(1) vertex terms: all / W / Wbar"] = [len(Vall), len(Wt), len(Wbt)]
    ch = {}
    for mono in Vall:
        ch.setdefault(charge(mono), set()).add(" ".join(sorted(ALLNAMES[g % NP] for g in mono)))
    log["(1) charges occurring"] = sorted(ch)
    log["(1) charge of the W terms"] = sorted({charge(mo) for mo in Wt})
    log["(1) charge of the Wbar terms"] = sorted({charge(mo) for mo in Wbt})
    log["(1) W terms (leg types)"] = sorted({" ".join(sorted(ALLNAMES[g % NP] for g in mo)) for mo in Wt})
    log["(1) charge-0 terms with a charged coordinate"] = sorted(
        t for t in ch.get(0, ()) if any(n.split("^")[0].rsplit("_", 1)[0] in ("phi", "psi2") for n in t.split()))
    log["(1) number of leg types with charge 1 / 2"] = [len(ch.get(1, ())), len(ch.get(2, ()))]
    print(json.dumps(log, default=str)[:3000], f"[{time.time() - t0:.0f}s]", flush=True)
    # (2) lines
    a0, b0 = md.idx[p] * NP, md.idx[neg4(p)] * NP
    lines = {"split gauge": line_op(md, S, ds, p, "Gsplit"), "heat kernel": heat_line(md, S, p),
             "standard gauge G0": line_op(md, S, ds, p, "G0")}
    for nm, op in lines.items():
        prs = []
        for A in range(NP):
            for B in range(NP):
                if op({tuple(sorted((a0 + A, b0 + B))): gq(1)}):
                    prs.append((A, B))
        bad = sorted({(ALLNAMES[A], ALLNAMES[B]) for A, B in prs if CHARGE.get(A, 0) + CHARGE.get(B, 0)})
        mix = sorted({(ALLNAMES[A], ALLNAMES[B]) for A, B in prs
                      if flavour(A) and flavour(B) and flavour(A) != flavour(B)})
        log[f"(2) {nm}: joined pairs / non-neutral / flavour-changing"] = [len(prs), bad[:12], mix[:12]]
        print(nm, len(prs), len(bad), len(mix), f"[{time.time() - t0:.0f}s]", flush=True)
    # (3) projector
    Pi = {name: at(ds[name]["Pi"], p) for name in ("chiral1",)}["chiral1"]
    loc = {0: "phi", 2: "psi2", 8: "phi^+", 10: "psi2^+"}
    log["(3) Pi on the charged coordinates of one flavour (coordinate -> images)"] = {
        loc[j]: sorted(CHN[i % 8] + ("^+" if i >= 8 else "") for i in Pi.get(j, {})) for j in loc}
    # (T) contact types and pairs
    def conj(A):
        return A + NFP if A < NFP else A - NFP
    pairs = set()
    for name, idxs in BLOCKS:
        for j, colj in at(ds[name]["hp"], k).items():
            for i, cf in colj.items():
                if cf:
                    pairs.add(tuple(sorted((ALLNAMES[idxs[j]], ALLNAMES[conj(idxs[i])]))))
    ctypes = {t for pr in pairs for t in pr}
    two = sorted({" ".join(ALLNAMES[g % NP] for g in mo) for mo in Vall if sum(ALLNAMES[g % NP] in ctypes for g in mo) >= 2})
    log["(T) contact pairs"] = sorted(pairs)
    log["(T) vertex terms with two or more contact-type legs"] = two
    # (3') two cohomology legs and one acyclic leg
    three = {}
    for third in modes:
        others = [q for q in modes if q != third]
        X = clean(projector(md, ds, others)(acyclic_projector(md, ds, [third])(Vall)))
        three[f"acyclic leg at mode {modes.index(third)}"] = names(md, X, third)
    log["(3') I(Pi, Pi, (1-Pi)) non-zero terms (acyclic leg marked *)"] = three
    # (B1), (B2)
    for tag, V in (("W off, Wbar on", V0), ("W and Wbar on", Vall)):
        res = {}
        hist = {}
        for types in itertools.product("AB", repeat=3):
            X = V
            for q, ty in zip(modes, types):
                X = typed_projector(md, ds, [q], ty)(X)
            X = clean(X)
            if X:
                hist["".join(types)] = len(X)
        res["(B1) holomorphic terms by leg types"] = hist
        two_ = {}
        for third in modes:
            others = [q for q in modes if q != third]
            X = acyclic_projector(md, ds, others[1:])(acyclic_projector(md, ds, others[:1])(V))
            XB = clean(typed_projector(md, ds, [third], "B")(X))
            two_[f"third leg at mode {modes.index(third)}"] = {"B-type terms": len(XB), "legs": names(md, XB, third)[:8]}
        res["(B2) two acyclic legs, B-type third leg"] = two_
        one = {}
        for acy in modes:
            others = [q for q in modes if q != acy]
            X = clean(projector(md, ds, others)(acyclic_projector(md, ds, [acy])(V)))
            XB = clean(S.add(X, S.scale(-1, typed_projector(md, ds, others, "A")(X))))
            one[f"acyclic leg at mode {modes.index(acy)}"] = {"terms": len(X), "with a B-type cohomology leg": len(XB)}
        res["(B2) one acyclic leg"] = one
        log[f"(B) {tag}"] = res
        print(tag, json.dumps(res, default=str)[:1500], f"[{time.time() - t0:.0f}s]", flush=True)
    log["time (s)"] = round(time.time() - t0, 1)
    json.dump(log, open(os.path.join(OUTDIR, "facts3.json"), "w"), indent=1, default=str)
    print(json.dumps({k_: v for k_, v in log.items() if k_.startswith(("(3)", "(T)", "(3')"))}, default=str)[:4000], flush=True)
