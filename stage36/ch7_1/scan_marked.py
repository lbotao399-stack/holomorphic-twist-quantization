#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- two-loop graphs on three-letter words (the 3 -> 2 sector of s_2 and u_2) along the affine gauge
segments, every field on every line, exact Q(i, sqrt2) arithmetic at a generic point, path parameter symbolic.

For a planar two-loop diagram Gamma of stage31/twoloop/topologies.py (O = tr(X0 X1 X2 Z), outputs E(p1), E'(p2)
projected by pi onto the holomorphic zero-form letters) and a segment (1-t) Q_0 + t Q_1 (seg 1: Q_std -> Q_mid,
seg 2: Q_mid -> Q_split), three kinds of numerators are computed:

  'S'  : cut -Delta on line c, P_t on the other four lines                         (the integrand of s_{2,t})
  'Pp' : cut -Delta on line c, P'_t on line m != c, P_t on the other three          (u_{2,t}, marked uncut line)
  'R'  : P_dG on line c (the boundary kernel R_t(eps) replaces the cut), P_t else   (u_{2,t}, marked cut)

(line operators and their kernel identities: marked_lines.py).  The 'Pp' and 'R' numerators are recorded with the
sign of the dt-coefficient of the family kernels.  In the engine's operator conventions (marked_lines.py: check (a)
[D_M, P_G] = k^2 cut and check (c) [D_M, P']_+ = k^2 P_dG) the family identity
[Q + dt d_t, dP~] = dK~_eps - dK~_L holds with  P~ = P_t + dt P',  K~ = K - dt R_t  (derived in README); so 'Pp' carries
+1, times -1 when the odd operator P' is applied before the odd cut (dt is moved to the far left), and 'R' carries -1.  The proper-time factors
(l on the marked line, eps on the marked cut) are not part of the numerators.

Point: 'generic'[n] (momenta scaled by n) = external momenta and the two free loop momenta generic rational 4-vectors (off the holomorphic
plane); 'plane' = all momenta in the plane spanned by the holomorphic vectors b, c of stage31 (p_{-a} = 0).
Usage: python3 scan_marked.py <diag,...> <word;word> <seg> <point> <kinds e.g. S,Pp,R> [tag] [t numeric]
Output: out/scan_<tag>_d<i>_seg<seg>_<point>.jsonl, one JSON line per numerator.
"""
from pathlib import Path
import sys, json, time
from fractions import Fraction as Fr
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import marked_lines as ML                 # noqa: E402
GR, QP, MC, Exact = ML.GR, ML.QP, ML.MC, ML.Exact
import ring                               # noqa: E402
import covd_check as CV                   # noqa: E402

T = ring.BASE[15]                         # the free ring slot ("unused") carries the path parameter

# generic point (fixed seeds: hand-chosen rationals)
P1G = (Fr(2, 3), Fr(-5, 7), Fr(1, 4), Fr(3, 11))
P2G = (Fr(-1, 5), Fr(2, 9), Fr(7, 13), Fr(-3, 8))
KG = [(Fr(1, 3), Fr(2, 5), Fr(-4, 7), Fr(5, 6)), (Fr(-2, 3), Fr(1, 7), Fr(3, 5), Fr(1, 9))]
# holomorphic plane (stage31/scan.py)
B = CV.holo(sp.Rational(2, 3), sp.Rational(-5, 7))
C = CV.holo(sp.Rational(3, 4), sp.Rational(1, 5))
KAP = [(sp.Rational(3, 7), sp.Rational(-2, 5)), (sp.Rational(5, 11), sp.Rational(1, 3))]


def vecp(x, y):
    return tuple(sp.expand(x * b + y * c) for b, c in zip(B, C))


DELTA = ring.BASE[0]                      # ring slot q0 (unused at numerical momenta) carries delta


def antiholo(m1, m2):
    """4-vector with (+a) components 0 and (-a) components (m1, m2)"""
    v = sp.symbols("v0:4")
    eqs = [sum(MC.SIG[mu][0, a] * v[mu] for mu in range(4)) for a in range(2)] + \
          [sum(MC.SIG[mu][1, a] * v[mu] for mu in range(4)) - (m1, m2)[a] for a in range(2)]
    sol = sp.solve(eqs, v, dict=True)[0]
    return tuple(sp.expand(sol[x]) for x in v)


MQ = antiholo(sp.Rational(4, 9), sp.Rational(-7, 5))
ML_ = antiholo(sp.Rational(-3, 8), sp.Rational(5, 13))


def point_data(point):
    """('plane'|'generic'|'planeD')[scale]: external momenta p1, p2 and the two prescribed loop momenta.
    'planeD': p1, p2 and the plus components of the loop momenta as in 'plane', minus components delta * (MQ, ML_)
    with delta symbolic (ring slot q0): the coefficient of delta^1 is the part of the numerator linear in the
    antiholomorphic loop components, the only part that survives in the eps -> 0 limit of a marked graph."""
    base = point.rstrip("0123456789")
    sc = int(point[len(base):]) if point[len(base):] else 1
    if base == "plane":
        p1, p2, ks = vecp(1, 0), vecp(0, 1), [vecp(*KAP[0]), vecp(*KAP[1])]
    elif base == "planeD":
        p1, p2 = vecp(1, 0), vecp(0, 1)
        ks = [tuple(a + DELTA * b for a, b in zip(vecp(*KAP[0]), MQ)),
              tuple(a + DELTA * b for a, b in zip(vecp(*KAP[1]), ML_))]
    else:
        p1, p2, ks = P1G, P2G, KG
    sv = lambda v: tuple(sc * x for x in v)
    return sv(p1), sv(p2), [sv(k) for k in ks]


def free_pair(G, point):
    p1, p2, ks = point_data(point)
    for pair in (("X0", "X1"), ("X0", "X2"), ("X1", "X2")):
        try:
            pres = {pair[0]: ks[0], pair[1]: ks[1]}
            GR.route(G, pres, p1, p2)
            return pres
        except Exception:
            continue
    raise RuntimeError("no free pair")


def build(idx, point):
    G, emb = GR.all_diagrams()[idx]
    pres = free_pair(G, point)
    p1, p2, _ = point_data(point)
    gr = GR.Graph(G, emb, pres, p1, p2, keys=())
    return G, gr


def amplitude(gr, O, ops, order_sign=1):
    md, S = gr.md, gr.md.S
    F = O
    for v in gr.order:
        F = S.mul(F, gr.V[v])
        for lab in gr.after[v]:
            F = ops[lab](F)
            if not F:
                return {}
    return S.scale(order_sign, S.clean(F))


def application_order(gr):
    seq = []
    for v in gr.order:
        seq += gr.after[v]
    return seq


def run(idxs, words, seg, point, kinds, tag, tval=None):
    kG, kdG, kGp = ML.install(seg, T if tval is None else tval, f"s{seg}_")
    for idx in idxs:
        t0 = time.time()
        G, gr = build(idx, point)
        md = gr.md
        D = {lab: (ML.derivation(md, kG, lab, 1), ML.derivation(md, kdG, lab, 1), ML.derivation(md, kGp, lab, 0))
             for lab in gr.labels}
        opsP = {lab: ML.op_P(md, gr.E[lab], D[lab][0]) for lab in gr.labels}
        opsdG = {lab: ML.op_P(md, gr.E[lab], D[lab][1]) for lab in gr.labels}
        opsPp = {lab: ML.op_Pprime(md, gr.E[lab], D[lab][2]) for lab in gr.labels}
        opsCut = {lab: ML.op_cut(md, gr.E[lab]) for lab in gr.labels}
        seq = application_order(gr)
        outp = HERE / "out" / f"scan_{tag}_d{idx}_seg{seg}_{point}.jsonl"
        fh = open(outp, "w")
        print(GR.name(G), "setup", round(time.time() - t0), "s", flush=True)
        for word in words:
            O, odd = gr.operator(word)
            for c in gr.labels:
                jobs = []
                if "S" in kinds:
                    jobs.append(("S", None))
                if "Pp" in kinds:
                    jobs += [("Pp", m) for m in gr.labels if m != c]
                if "R" in kinds:
                    jobs.append(("R", None))
                for kind, m in jobs:
                    t1 = time.time()
                    ops = dict(opsP)
                    sign = 1
                    if kind == "S":
                        ops[c] = opsCut[c]
                    elif kind == "Pp":
                        ops[c] = opsCut[c]
                        ops[m] = opsPp[m]
                        sign = -1 if seq.index(m) < seq.index(c) else 1
                    else:
                        ops[c] = opsdG[c]
                        sign = -1
                    F = amplitude(gr, O, ops, sign)
                    cls = gr.cls(F)
                    row = {"diagram": idx, "word": " ".join(word), "seg": seg, "point": point, "kind": kind,
                           "cut": c, "marked": m, "odd": odd, "n_terms_raw": len(F),
                           "class": {f"{a} {b}": str(sp.factor(v)) for (a, b), v in cls.items()},
                           "seconds": round(time.time() - t1, 1)}
                    fh.write(json.dumps(row) + "\n")
                    fh.flush()
                    print(" ".join(word), kind, c, m, row["class"] if row["class"] else 0, row["seconds"], "s",
                          flush=True)
        fh.close()


if __name__ == "__main__":
    idxs = [int(x) for x in sys.argv[1].split(",")]
    words = [tuple(w.split(",")) for w in sys.argv[2].split(";")]
    seg = int(sys.argv[3])
    point = sys.argv[4]
    kinds = sys.argv[5].split(",")
    tag = sys.argv[6] if len(sys.argv) > 6 else "x"
    tval = sp.Rational(sys.argv[7]) if len(sys.argv) > 7 else None      # numeric path parameter (else symbolic)
    run(idxs, words, seg, point, kinds, tag, tval)
