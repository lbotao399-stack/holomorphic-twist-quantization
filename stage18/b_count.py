"""Stage 18: the letter-type facts behind the B-count, on the full cubic vertex of the original theory.

B-type cohomology components: b and beta and their forms (vector h0,h2,h3,h6; chiral h3,h5,h6,h7).
 (B1) every holomorphic vertex term (all three legs on cohomology) has exactly one B-type leg, or none
      (superpotential gamma gamma gamma);
 (B2) a vertex term with at least one acyclic leg has no B-type cohomology leg:
        two legs acyclic, the third on cohomology  ->  third leg A-type only;
        one leg acyclic, two on cohomology          ->  zero, except the superpotential terms, whose
                                                       cohomology legs are phib phib (A-type);
 with and without the antichiral superpotential.
"""
import sys, os, json, time, itertools
from two_free_legs import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    add_typed_projectors(ds)
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    for gb, tag in ((0, "no superpotential"), (Fr(1), "with superpotential")):
        md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)}, cp, ds)
        V = vertex(md, S, [p, k, m], cp, 0, gb)
        modes = [p, k, m]
        res = {}
        # (B1): all legs on cohomology; count B-type legs per term
        hist = {}
        for types in itertools.product("AB", repeat=3):
            X = V
            for q, ty in zip(modes, types):
                X = typed_projector(md, ds, [q], ty)(X)
            X = clean(X)
            if X:
                hist["".join(types)] = len(X)
        res["(B1) holomorphic terms by B-type legs (leg types at the three modes: terms)"] = hist
        # (B2): two acyclic legs, third B-type
        two = {}
        for third in modes:
            others = [q for q in modes if q != third]
            X = acyclic_projector(md, ds, others[1:])(acyclic_projector(md, ds, others[:1])(V))
            two[f"third leg at mode {modes.index(third)}: B-type terms"] = len(clean(typed_projector(md, ds, [third], "B")(X)))
            two[f"third leg at mode {modes.index(third)}: A-type terms"] = len(clean(typed_projector(md, ds, [third], "A")(X)))
        res["(B2) two acyclic legs"] = two
        one = {}
        for acy in modes:
            others = [q for q in modes if q != acy]
            X = projector(md, ds, others)(acyclic_projector(md, ds, [acy])(V))
            X = clean(X)
            XB = clean(S.add(X, S.scale(-1, typed_projector(md, ds, others, "A")(X))))
            one[f"acyclic leg at mode {modes.index(acy)}"] = {"terms": len(X), "terms with a B-type cohomology leg": len(XB), "legs": names(md, X)[:6]}
        res["(B2) one acyclic leg"] = one
        log[tag] = res
        print(tag, json.dumps(res, default=str)[:1500], f"[{time.time() - t0:.0f}s]", flush=True)
    ok_ = all(all(v == 0 for kk, v in log[t]["(B2) two acyclic legs"].items() if "B-type" in kk) and
              all(e["terms with a B-type cohomology leg"] == 0 for e in log[t]["(B2) one acyclic leg"].values()) for t in log)
    hol_ok = all(set(log[t]["(B1) holomorphic terms by B-type legs (leg types at the three modes: terms)"]) <= {"ABA", "AAB", "BAA", "AAA"} for t in log)
    log["(B1) every holomorphic term has at most one B-type leg"] = hol_ok
    log["(B2) no term with an acyclic leg has a B-type cohomology leg"] = ok_
    print(log["(B1) every holomorphic term has at most one B-type leg"], log["(B2) no term with an acyclic leg has a B-type cohomology leg"])
    json.dump(log, open(os.path.join(OUTDIR, "b_count.json"), "w"), indent=1, default=str)
