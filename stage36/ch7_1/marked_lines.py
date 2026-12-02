#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- Feynman rules of the gauge path, including the two kernels that only the transport uses.

Engine: the Stage 23/24/31 manuscript engine (convention C111; see README for the C135 dictionary), block matrices
per multiplet in momentum space (MC.free.data).  Pieces of the standard gauge G0 (Pi = iota pi):
    H  = Pi G0 Pi,  X = Pi G0 (1-Pi) + (1-Pi) G0 Pi,  A0 = (1-Pi) G0 (1-Pi),  Ah = q^2 h
Affine segments of lem:gauges (C136):
    seg 1:  QGF_{t,0}  = (1-t) G0 + t Gmid    = H + A0 + (1-t) X          (Gmid = H + A0)
    seg 2:  QGF_{1,t'} = (1-t') Gmid + t' GS  = H + (1-t') A0 + t' Ah     (GS = H + Ah)
For a segment (1-t) Q_0 + t Q_1 the family propagator over Omega^*([0,1]) is (Costello, Ch. 5)
    P~(eps,L) = P_t(eps,L) - dt P'_t(eps,L),   P'_t = QGF_t (Q_1 - Q_0) int_eps^L l K_l dl = Q_0 Q_1 int l K_l,
    K~_l     = K_l - dt R_t(l),                R_t(l) = (Q_1 - Q_0) l K_l,
so the transport uses three line kernels besides P_t: dG := Q_1 - Q_0 (odd; seg 1: -X, seg 2: Ah - A0),
G' := QGF_t dG (even; seg 1: -(H + A0) X, seg 2: A0 Ah; t-independent).

Line operators on polynomials of the two modes of a line (Delta = legacy edge Laplacian, Delta_phys = -Delta):
    P_G   : (1/2)(D_G Delta + Delta D_G)        (MC.physical_propagator; G odd)
    cut   : -Delta                              (heat kernel Kcheck / K)
    P'    : sigma' (1/2)(D_G' Delta - Delta D_G')    (G' even; sigma' fixed below by the kernel identity)
Checks (this file, run as a script): on every pair of generators of one line at a generic 4D momentum k
    (a) [D_M, P_G]     = k^2 (cut)                  ([M, G] = k^2: the propagator identity)
    (b) [D_M, P_dG]    = 0                          ([M, dG] = 0)
    (c) [D_M, P']_+    = k^2 P_dG                   ([M, G'] = k^2 dG: the numerator of eq:Pt-prime-homotopy)
    (d) G_t^2 = 0, [M, G_t] = k^2, G' = QGF_t dG = -dG QGF_t, dG^2 = 0 (matrices, symbolic t)
"""
from pathlib import Path
import sys, json, itertools, time
from fractions import Fraction as Fr
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "twoloop"))
sys.path.insert(0, str(ROOT / "stage24"))
import graphs as GR                    # noqa: E402  (stage31 two-loop engine; imports stage24 q1_pairs, stage23 MC)
QP, MC, Exact = GR.QP, GR.MC, GR.Exact
NP, NF = MC.NP, MC.NF
Qs = MC.free.Q
QSQ = sum(q * q for q in Qs)


def pieces():
    out = {}
    for kind, d in QP.DATA.items():
        n = d["M"].shape[0]
        I_ = sp.eye(n)
        Pi, G0, h = d["Pi"], d["G0"], d["h"]
        ex = lambda A: A.applyfunc(sp.expand)
        H = ex(Pi * G0 * Pi)
        X = ex(Pi * G0 * (I_ - Pi) + (I_ - Pi) * G0 * Pi)
        A0 = ex((I_ - Pi) * G0 * (I_ - Pi))
        Ah = ex(QSQ * h)
        out[kind] = dict(H=H, X=X, A0=A0, Ah=Ah, M=d["M"], n=n)
    return out


PC = pieces()


def seg_matrices(seg, t):
    """(G_t, dG, G') per block for a segment at parameter t (sympy number or symbol)"""
    res = {}
    for kind, p in PC.items():
        H, X, A0, Ah = p["H"], p["X"], p["A0"], p["Ah"]
        if seg == 1:
            G, dG = H + A0 + (1 - t) * X, -X
        else:
            G, dG = H + (1 - t) * A0 + t * Ah, Ah - A0
        G = G.applyfunc(sp.expand)
        dG = dG.applyfunc(sp.expand)
        Gp = (G * dG).applyfunc(sp.expand)
        res[kind] = (G, dG, Gp)
    return res


def install(seg, t, tag):
    """install DATA keys  f'{tag}G', f'{tag}dG', f'{tag}Gp'  for (segment, t)"""
    for kind, (G, dG, Gp) in seg_matrices(seg, t).items():
        d = QP.DATA[kind]
        d[tag + "G"], d[tag + "dG"], d[tag + "Gp"] = G, dG, Gp
    return tag + "G", tag + "dG", tag + "Gp"


def matrix_checks():
    t = sp.Symbol("t")
    out = {}
    for seg in (1, 2):
        for kind, (G, dG, Gp) in seg_matrices(seg, t).items():
            M = PC[kind]["M"]
            n = PC[kind]["n"]
            z = lambda A: all(sp.expand(x) == 0 for x in A)
            out[f"seg{seg} {kind}"] = {
                "G_t^2 = 0": z(G * G),
                "[M,G_t] = k^2": z(M * G + G * M - QSQ * sp.eye(n)),
                "[M,dG] = 0": z(M * dG + dG * M),
                "dG^2 = 0": z(dG * dG),
                "G_t dG + dG G_t = 0": z(G * dG + dG * G),
                "G' t-independent": z(Gp.diff(t)),
                "[M,G'] = k^2 dG": z(M * Gp - Gp * M - QSQ * dG),
            }
    return out


# ---------------------------------------------------------------------------------------------------------------
# line operators on a GraphModes edge
# ---------------------------------------------------------------------------------------------------------------
def derivation(md, key, lab, parity):
    return md.S.derivation(md.lifted(QP.DATA, key, [lab, "-" + lab])[0], parity)


def op_P(md, E, D):
    return lambda F: MC.physical_propagator(md, E, D, F)


def op_cut(md, E):
    L = E.laplacian(1)
    return lambda F: md.S.scale(-1, L(F))


SIGMA_PRIME = 1          # fixed by check (c) below


def op_Pprime(md, E, Dp, sigma=None):
    sigma = SIGMA_PRIME if sigma is None else sigma
    L = E.laplacian(1)
    S = md.S
    half = Exact.const(sp.Rational(sigma, 2))

    def f(F):
        return S.scale(half, S.sub(Dp(L(F)), L(Dp(F))))
    return f


def kernel_checks(seg=1, tval=sp.Rational(2, 7)):
    """the identities (a)-(c) on every generator pair of one line at a generic 4D momentum"""
    diags = GR.all_diagrams()
    G, emb = diags[0]
    p1 = (Fr(2, 3), Fr(-5, 7), Fr(1, 4), Fr(3, 11))
    p2 = (Fr(-1, 5), Fr(2, 9), Fr(7, 13), Fr(-3, 8))
    pres = {"X0": (Fr(1, 3), Fr(2, 5), Fr(-4, 7), Fr(5, 6)), "X1": (Fr(-2, 3), Fr(1, 7), Fr(3, 5), Fr(1, 9))}
    gr = GR.Graph(G, emb, pres, p1, p2, keys=("G0",))
    md, S = gr.md, gr.md.S
    kG, kdG, kGp = install(seg, tval, f"chk{seg}_")
    lab = gr.labels[3]
    E = gr.E[lab]
    DGt, DdG, DGp = derivation(md, kG, lab, 1), derivation(md, kdG, lab, 1), derivation(md, kGp, lab, 0)
    DM = derivation(md, "M", lab, 1)
    k = md.mom[lab]
    ksq = sum((x * x for x in k), Fr(0))
    PG, PdG, cut = op_P(md, E, DGt), op_P(md, E, DdG), op_cut(md, E)
    res = {"(a) [D_M,P_G] = k^2 cut": True, "(b) [D_M,P_dG] = 0": True,
           "(c) [D_M,P']_+ = k^2 P_dG (sigma'=+1)": True, "(c') sigma'=-1": True, "(c'') symmetric bracket": True,
           "nonzero P' pairs": 0, "pairs tested": 0}
    Pp_plus, Pp_minus = op_Pprime(md, E, DGp, 1), op_Pprime(md, E, DGp, -1)
    L = E.laplacian(1)
    Pp_sym = lambda F: S.scale(Exact.const(sp.Rational(1, 2)), S.add(DGp(L(F)), L(DGp(F))))
    for a, b in itertools.product(range(NP), repeat=2):
        F = S.mul({(md.idx[lab] * NP + a,): Exact.const(1)}, {(md.idx["-" + lab] * NP + b,): Exact.const(1)})
        if not F:
            continue
        res["pairs tested"] += 1
        lhs = S.sub(DM(PG(F)), PG(DM(F)))
        if S.clean(S.sub(lhs, S.scale(Exact.const(sp.Rational(ksq.numerator, ksq.denominator)), cut(F)))):
            res["(a) [D_M,P_G] = k^2 cut"] = False
        if S.clean(S.sub(DM(PdG(F)), PdG(DM(F)))):
            res["(b) [D_M,P_dG] = 0"] = False
        kk = Exact.const(sp.Rational(ksq.numerator, ksq.denominator))
        for name, op in (("(c) [D_M,P']_+ = k^2 P_dG (sigma'=+1)", Pp_plus), ("(c') sigma'=-1", Pp_minus),
                         ("(c'') symmetric bracket", Pp_sym)):
            lhs = S.add(DM(op(F)), op(DM(F)))
            if S.clean(S.sub(lhs, S.scale(kk, PdG(F)))):
                res[name] = False
        if S.clean(Pp_plus(F)):
            res["nonzero P' pairs"] += 1
    return res


if __name__ == "__main__":
    t0 = time.time()
    out = {"matrix checks": matrix_checks()}
    print(json.dumps(out["matrix checks"], indent=0), flush=True)
    for seg in (1, 2):
        out[f"kernel checks seg {seg}"] = kernel_checks(seg)
        print(seg, out[f"kernel checks seg {seg}"], flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    (HERE / "out" / "marked_lines.json").write_text(json.dumps(out, indent=1, default=str))
