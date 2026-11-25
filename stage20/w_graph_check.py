"""Stage 20: graph-level check of the charge argument (w_balance.py) on Q_1 tr(psi_+ D_{+(a} D_{+b)} phib).

Same graphs as diagrams_psi_DDphib.py (original theory, split gauge, external legs on the letters), three ways:
  (a) W off (as before),
  (b) the chiral superpotential W = (g/3) tr phi^3 switched on at both vertices,
  (c) W on, and every vertex term containing phi, psi2, phi^+ or psi2^+ deleted.
The charge argument predicts (a) = (b) = (c) = the holomorphic class.
"""
import sys, os, json, time, itertools
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE20)
from diagrams_psi_DDphib import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))
CHARGED = {12, 14, 32, 34}


def vertices_with_W(su, triple):
    md, S, cp = su.md, su.S, su.cp
    md.active = list(triple) + [md.negof[m] for m in triple]
    dat = build(md)
    want = sorted(md.idx[m] for m in triple)
    out = {}
    for k, coef in cp["chiral"].items():
        P = gauge_fix(S, S.scale(coef, dat["U"][k]), dat["Psi"])
        P = {mono: cf for mono, cf in P.items() if sorted(g // md.n for g in mono) == want}
        if P:
            out["W: " + k] = to_poly(P)
    md.active = list(md.modes)
    return out


def total_for(su, O, V1, V2):
    total, used = {}, set()
    for (n1, I1), (n2, I2) in itertools.product(V1.items(), V2.items()):
        for c_, res in triangle_parts(su, O, I1, I2, "Gsplit").items():
            for mono, (rat, ell) in res.items():
                if rat or ell:
                    used.add((n1, n2, c_))
                r0, l0 = total.get(mono, (Poly(), Poly()))
                total[mono] = (r0 + rat, l0 + ell)
    return {m_: v for m_, v in total.items() if v[0] or v[1]}, used


if __name__ == "__main__":
    t0, log = time.time(), {}
    su = get_setup(True)
    add_gauge(su, "Gsplit")
    md, S = su.md, su.S
    trip1, trip2 = ["-k1", "k2", "p1"], ["-k2", "k3", "p2"]
    prep = lambda D: {k: v for k, v in ((k, {m_: c for m_, c in su.Rext(v).items() if c}) for k, v in D.items()) if v}
    A1, A2 = prep(structure_vertices(su, trip1)), prep(structure_vertices(su, trip2))
    W1, W2 = prep(vertices_with_W(su, trip1)), prep(vertices_with_W(su, trip2))
    B1, B2 = dict(A1, **W1), dict(A2, **W2)
    strip = lambda D: {k: v for k, v in ((k, {m_: c for m_, c in v.items() if not any(g % NP in CHARGED for g in m_)}) for k, v in D.items()) if v}
    C1, C2 = strip(B1), strip(B2)
    log["W structures with letter outputs at the two vertices"] = [sorted(W1), sorted(W2)]
    log["structures left after deleting charged terms"] = [len(C1), len(C2)]
    print(log, f"[{time.time() - t0:.0f}s]", flush=True)
    patterns = {"D_1 D_1 (k=0,0)": (0, 0), "D_1 D_2 (k=0,1)": (0, 1), "D_2 D_2 (k=1,1)": (1, 1)}
    for lab, dY in patterns.items():
        O = su.operator("be", "g", (), dY)
        ho, _, _ = su.local("be", "g", "hol", True, (), dY)
        res = {}
        for case, (U1, U2) in {"(a) W off": (A1, A2), "(b) W on": (B1, B2), "(c) W on, charged terms deleted": (C1, C2)}.items():
            tot, used = total_for(su, O, U1, U2)
            same = set(tot) == set(ho) and all(not (tot[m_][0] - ho[m_][0]) and not tot[m_][1] for m_ in tot)
            res[case] = {"= holomorphic class": same, "non-zero graphs": len(used),
                         "graphs with a W vertex": sorted(str(u) for u in used if u[0].startswith("W") or u[1].startswith("W"))}
        log[lab] = res
        print(lab, json.dumps(res), f"[{time.time() - t0:.0f}s]", flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "w_graph_check.json"), "w"), indent=1, default=str)
