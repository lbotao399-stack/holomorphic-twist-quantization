"""Stage 20: the one-loop graphs of the ORIGINAL theory for  Q_1 tr( psi_+  D_{+(a} D_{+b)} phib ),  resolved by
which physical cubic vertex sits at each of the two interaction vertices and where the marked (heat-kernel) edge is.

Engine of Stage 12 (full physical theory, 40 coordinates per mode, couplings from the master equation), symbolic
momenta, external legs restricted to the letters (class mode), split gauge G_split = iota dbar^* p + q^2 h'
(Stage 17).  Operator O = Y(-k3) R(p0) X(k1) with X = be (closed representative of psi_+), Y = g (phib) carrying
the holomorphic derivatives d_a d_b (a, b in {1, 2}).
Triangle: edges e1: X -- I1 (k1), e2: I1 -- I2 (k2), e3: I2 -- Y (k3); I1 has legs (-k1, k2, p1), I2 (-k2, k3, p2).
For every pair (structure at I1, structure at I2) and every position of the marked edge the class is computed;
the non-zero ones are listed with the physical legs of each vertex on the internal lines.
"""
import sys, os, json, time, itertools
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE20, "..", "stage17"))
from covletters import *
from split_gauge import add_gauge
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def structure_vertices(su, triple):
    """{structure name: gauge-fixed vertex polynomial with one leg on each mode of the triple}"""
    md, S, cp = su.md, su.S, su.cp
    md.active = list(triple) + [md.negof[m] for m in triple]
    dat = build(md)
    want = sorted(md.idx[m] for m in triple)
    out = {}
    pieces = [("gauge", k, dat["Tv"][k], cp["gauge"][k]) for k in cp["gauge"]]
    pieces += [("matter", k, dat["G"][k], cp["matter"][k]) for k in cp["matter"]]
    pieces += [("antichiral", k, dat["U"][k], cp["antichiral"][k]) for k in cp["antichiral"]]
    for kind, k, pol, coef in pieces:
        P = gauge_fix(S, S.scale(coef, pol), dat["Psi"])
        P = {mono: cf for mono, cf in P.items() if sorted(g // md.n for g in mono) == want}
        if P:
            out[k] = to_poly(P)
    md.active = list(md.modes)
    return out


def triangle_parts(su, O, I1, I2, gkey):
    S, Se = su.S, su.Se
    DG = {e: su.DG[(gkey, e)] for e in (1, 2, 3)}
    T1P = cross_propagator(S, Se[1], DG[1], O, I1)
    T1K = cross_bracket(S, Se[1], O, I1)
    W = {}
    if T1P:
        UPP = cross_propagator(S, Se[3], DG[3], T1P, I2)
        UPK = cross_bracket(S, Se[3], T1P, I2)
        W[2] = Se[2].laplacian(1)(UPP) if UPP else {}
        W[3] = self_propagator(S, Se[2], DG[2], UPK) if UPK else {}
    if T1K:
        UKP = cross_propagator(S, Se[3], DG[3], T1K, I2)
        W[1] = self_propagator(S, Se[2], DG[2], UKP) if UKP else {}
    res = {}
    for c_, pol in W.items():
        for mono, N in pol.items():
            N = N if isinstance(N, Poly) else Poly.const(N)
            a_, b_ = su.table.integrate(N, c_)
            if a_ or b_:
                r0, l0 = res.setdefault(c_, {}).get(mono, (Poly(), Poly()))
                res[c_][mono] = (r0 + a_, l0 + b_)
    return res


def internal_legs(su, P, modes):
    md = su.md
    return sorted({" ".join(ALLNAMES[g % NP] for g in mono if md.mode_of(g) in modes) for mono in P})


if __name__ == "__main__":
    t0, log = time.time(), {}
    su = get_setup(True)
    add_gauge(su, "Gsplit")
    md, S = su.md, su.S
    V1 = structure_vertices(su, ["-k1", "k2", "p1"])
    V2 = structure_vertices(su, ["-k2", "k3", "p2"])
    V1 = {k: su.Rext(v) for k, v in V1.items()}
    V2 = {k: su.Rext(v) for k, v in V2.items()}
    V1 = {k: {m_: c for m_, c in v.items() if c} for k, v in V1.items()}
    V2 = {k: {m_: c for m_, c in v.items() if c} for k, v in V2.items()}
    V1 = {k: v for k, v in V1.items() if v}
    V2 = {k: v for k, v in V2.items() if v}
    print("structures with letter outputs:", len(V1), len(V2), f"[{time.time() - t0:.0f}s]", flush=True)
    patterns = {"d1 d1": (1, 1), "d1 d2": (0, 1), "d2 d2": (0, 0)}
    # hv index 0 -> v_1 ... (see Setup.operator); keep the labels of entries.py: dY tuple of indices k in {0, 1}
    patterns = {"D_1 D_1 (k=0,0)": (0, 0), "D_1 D_2 (k=0,1)": (0, 1), "D_2 D_2 (k=1,1)": (1, 1)}
    for lab, dY in patterns.items():
        O = su.operator("be", "g", (), dY)
        ho, _, _ = su.local("be", "g", "hol", True, (), dY)
        contributions, total = [], {}
        for (n1, I1), (n2, I2) in itertools.product(V1.items(), V2.items()):
            parts = triangle_parts(su, O, I1, I2, "Gsplit")
            for c_, res in parts.items():
                for mono, (rat, ell) in res.items():
                    contributions.append({"marked edge": f"e{c_}", "vertex I1": n1, "vertex I2": n2, "output": su.word(mono),
                                          "class": repr(rat), "log(3/2)": repr(ell),
                                          "I1 internal legs": internal_legs(su, I1, ("-k1", "k2"))[:6],
                                          "I2 internal legs": internal_legs(su, I2, ("-k2", "k3"))[:6]})
                    r0, l0 = total.get(mono, (Poly(), Poly()))
                    total[mono] = (r0 + rat, l0 + ell)
        total = {m_: v for m_, v in total.items() if v[0] or v[1]}
        same = set(total) == set(ho) and all(not (total[m_][0] - ho[m_][0]) and not total[m_][1] for m_ in total)
        log[lab] = {"sum of the resolved graphs = holomorphic class": same,
                    "holomorphic class": {su.word(m_): repr(v[0]) for m_, v in ho.items()},
                    "non-zero graphs": contributions}
        print(lab, "graphs:", len(contributions), "sum = holomorphic:", same, f"[{time.time() - t0:.0f}s]", flush=True)
        for cdat in contributions:
            print("    ", cdat["marked edge"], "|", cdat["vertex I1"], "|", cdat["vertex I2"], "|", cdat["output"], "|", cdat["class"][:80], flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "diagrams_psi_DDphib.json"), "w"), indent=1, default=str)
