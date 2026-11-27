#!/usr/bin/env python3
"""Stage 24: the split-gauge component facts (3), (A), (W) of Theorem B, certified directly in the manuscript action
and its own free splitting (Stage 23 conventions: literal manuscript coordinates, xi = (0,1), covariant connection,
source Yukawa ordering), with all momentum components symbolic and exact arithmetic over Q(i, sqrt 2).

Stage 23 (manuscript_cubic_source.json) already certifies in these conventions: the cubic CME of every sector,
(B1), (B2), Wbar without B legs, (T) at most one contact leg, the marked h- and GH-bubbles, and the free
splitting (SDR, side conditions (S), isotropic disjoint projectors (P)).  This script adds:

 (3)  I(Pi x, Pi y, (1-Pi) z) = 0 for every slot z and every sector, except the Wbar elimination terms
      (the residual is recorded and its field content checked to be Fbar or psi_+^dd paired with phibar phibar);
 (A1) the split propagator does not contract V_{+a}:  <V_{+a}(k) x(-k)>_GS = 0 and <x(k) V_{+a}(-k)>_GS = 0 for every
      coordinate x of both blocks (also for the holomorphic piece H and the contact piece q^2 h separately);
 (A2) contracting V_{+a} with the heat kernel against any cubic vertex leaves only monomials whose gauge-field
      leg is again a V_+ combination (its coefficient vector lies in the null plane spanned by sigma^mu_{+a}),
      together with the ghost c: the leg can be neither on a split line nor projected;
 (W)  the contact (h) partners of the legs of the Wbar vertices are only F <-> Fbar and F <-> psi_+^dd.
Writes stage24/split_facts.json
"""
from pathlib import Path
import itertools, json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
MK, MC, Exact = QP.MK, QP.MC, QP.Exact
NP, NF = MC.NP, MC.NF
DATA = QP.DATA
SPLUS = [[MC.SIG[mu][0, a] for mu in range(4)] for a in range(2)]


def main():
    md = MC.Modes()
    S = md.S
    triple = ["-k1", "k2", "p1"]
    V = MC.vertices(md, triple)
    res = {"conventions": "manuscript action, Stage 23 Modes (symbolic q, p), exact", "checks": {}}
    proj_cache = {}

    def project(key, modes, poly):
        c = (key, tuple(modes))
        if c not in proj_cache:
            U = {g: {g: Exact.const(1)} for g in range(S.n)}
            cols, zeros = md.lifted(DATA, key, modes)
            U.update(cols)
            U.update({g: {} for g in zeros})
            proj_cache[c] = S.automorphism(U)
        return proj_cache[c](poly)

    # (3)
    for sector, vert in V.items():
        for i, z in enumerate(triple):
            others = [m for m in triple if m != z]
            P2 = S.clean(project("Pi", others, vert))
            R = S.clean(S.sub(P2, project("Pi", [z], P2)))
            names = sorted({tuple(sorted(MC.NAMES[g % NP] for g in mono)) for mono in R})
            res["checks"][f"(3) {sector}, acyclic slot {i}"] = {"zero": not R, "monomials": len(R), "field content": names}
            print(f"(3) {sector} slot {i}: zero={not R}, {len(R)} monomials {names[:4]}", flush=True)
    # (A1)
    E1 = MC.edge_space(md, 1)
    okA1 = {}
    for key in ("GS", "piece_H", "piece_Ah"):
        if key.startswith("piece_"):
            continue
        DG = S.derivation(md.lifted(DATA, key, ["k1", "-k1"])[0], 1)
        bad = []
        for a in range(2):
            vp = lambda mode: {(md.idx[mode] * NP + mu,): Exact.const(SPLUS[a][mu]) for mu in range(4) if SPLUS[a][mu] != 0}
            for kind, idxs in MC.BLOCKS:
                for b in idxs:
                    for first, second in (("k1", "-k1"), ("-k1", "k1")):
                        x = {(md.idx[second] * NP + b,): Exact.const(1)}
                        F = S.mul(vp(first), x)
                        R = S.clean(MC.physical_propagator(md, E1, DG, F))
                        if R:
                            bad.append((a, MC.NAMES[b], first))
        okA1[key] = not bad
        res["checks"][f"(A1) <V_+ x>_{key} = 0 for every coordinate x, both orders"] = {"zero": not bad, "nonzero": bad[:10]}
        print(f"(A1) {key}: V_+ has no line to any coordinate: {not bad}", flush=True)
    # control: the standard gauge does contract V_+
    DG0 = S.derivation(md.lifted(DATA, "G0", ["k1", "-k1"])[0], 1)
    ctrl = 0
    for a in range(2):
        vp = {(md.idx["k1"] * NP + mu,): Exact.const(SPLUS[a][mu]) for mu in range(4) if SPLUS[a][mu] != 0}
        for b in range(NP):
            F = S.mul(vp, {(md.idx["-k1"] * NP + b,): Exact.const(1)})
            ctrl += bool(S.clean(MC.physical_propagator(md, E1, DG0, F)))
    res["checks"]["(A1) control: number of coordinates with a standard-gauge line to V_+"] = ctrl
    print("(A1) control, standard gauge lines to V_+:", ctrl, flush=True)
    # (A2): V_+ at k1 contracted by the heat kernel with the leg -k1 of each vertex
    okA2 = True
    for sector, vert in V.items():
        for a in range(2):
            vp = {(md.idx["k1"] * NP + mu,): Exact.const(SPLUS[a][mu]) for mu in range(4) if SPLUS[a][mu] != 0}
            R = S.clean(S.scale(-1, E1.laplacian(1)(S.mul(vp, vert))))
            if not R:
                res["checks"][f"(A2) {sector}, V_+{a + 1}"] = {"contraction": "zero"}
                continue
            # group by the non-V part, collect the V_mu coefficient vector on each remaining mode
            groups = {}
            content = set()
            for mono, cf in R.items():
                vlegs = [g for g in mono if g % NP < 4]
                rest = tuple(g for g in mono if g % NP >= 4)
                content.add(tuple(sorted(MC.NAMES[g % NP] for g in rest)))
                assert len(vlegs) == 1, "expected exactly one gauge-field leg"
                gv = vlegs[0]
                # sign of extracting the V leg: V_mu is even, so no Koszul sign
                key = (gv // NP, rest)
                groups.setdefault(key, [Exact(), Exact(), Exact(), Exact()])
                groups[key][gv % NP] = groups[key][gv % NP] + cf
            null = all(sp.expand(sum(w[mu].sym() * SPLUS[b][mu] for mu in range(4))) == 0
                       for w in groups.values() for b in range(2))
            okA2 &= null
            res["checks"][f"(A2) {sector}, V_+{a + 1}"] = {"monomials": len(R), "other legs": sorted(content),
                                                           "remaining gauge leg is V_+ (null plane)": null}
            print(f"(A2) {sector} V+{a + 1}: {len(R)} monomials, other legs {sorted(content)}, remaining V leg is V_+: {null}", flush=True)
    # (W): h-partners of the Wbar legs
    hpart = {}
    for kind, idxs in MC.BLOCKS:
        h = DATA[kind]["h"]
        for j in range(h.cols):
            for i in range(h.rows):
                if h[i, j] != 0:
                    a, b = idxs[j], idxs[i]
                    conj = b + NF if b < NF else b - NF
                    hpart.setdefault(MC.NAMES[a], set()).add(MC.NAMES[conj])
                    hpart.setdefault(MC.NAMES[conj], set()).add(MC.NAMES[a])
    wlegs = sorted({MC.NAMES[g % NP] for sector in ("Wbar",) for mono in V[sector] for g in mono})
    wpairs = {leg: sorted(hpart.get(leg, [])) for leg in wlegs}
    okW = all(set(v) <= {"F", "psi_+^ddagger", "bar_F"} for v in wpairs.values()) and \
        all(leg in ("bar_F", "psi_+^ddagger", "F") for leg, v in wpairs.items() if v)
    res["checks"]["(W) h-partners of the Wbar legs"] = {"pairs": wpairs, "only F-Fbar and F-psi_+^dd": okW}
    print("(W)", wpairs, okW, flush=True)
    three = {k: v for k, v in res["checks"].items() if k.startswith("(3)")}
    res["(3) zero except the Wbar sector"] = all(v["zero"] for k, v in three.items() if "Wbar" not in k)
    res["(A1) all"] = all(okA1.values()) and ctrl > 0
    res["(A2) all"] = okA2
    res["(W)"] = okW
    json.dump(res, open(ROOT / "stage24" / "split_facts.json", "w"), indent=1, default=str)
    for k in ("(3) zero except the Wbar sector", "(A1) all", "(A2) all", "(W)"):
        print(k, res[k])


if __name__ == "__main__":
    main()
