#!/usr/bin/env python3
"""Stage 24: Feynman rules along the two paths  standard --t--> split --t'--> twisted,  and the Q_1 triangle of the
Konishi pair tr(phibar Psi) as an explicit polynomial in the path parameter.

Pieces of the gauge-fixing operator (per block, Pi = iota pi the projector on the free cohomology, q^2 = sum q_mu^2):
    H  = Pi G0 Pi                      holomorphic block (= GH)
    X  = Pi G0 (1-Pi) + (1-Pi) G0 Pi    mixed blocks
    A0 = (1-Pi) G0 (1-Pi)               acyclic block, standard gauge
    Ah = q^2 h                          acyclic block, split gauge (contact: no 1/q^2 after the proper-time integral)
Paths (Stage 19 legs, Stage 17 restriction):
    t in [0,1]:  G_t = H + A0 + (1-t) X               G_0 = G0 (standard),      G_1 = Gmid
    t in [1,2]:  G_t = H + (2-t) A0 + (t-1) Ah        G_1 = Gmid,               G_2 = GS (split)
    t' in [0,1]: G'_t' = H + (1-t') Ah                G'_0 = GS,                G'_1 = H (only cohomology on the lines)
Checks: Pi^2 = Pi, [M,Pi] = 0, H = GH, [M,h] = 1 - Pi; G_t^2 = 0 and [M,G_t] = q^2 for all t (symbolic); along t',
[M,G'_t'] = q^2 - t' q^2 (1-Pi): the t' path interpolates diagrams, it is not a family of gauges.
Line rules: <x_a(k) x_b(-k)> = -1/2 [d_G, Delta]_+ (x_a x_b) for each piece, and the heat-kernel line -Delta(x_a x_b),
in the spinor components k_{+a}, k_{-a} of the line momentum (common scalar factor of the proper-time integral omitted).
Triangle: operator X(k1) Y(-k3), vertices (-k1,k2,p1), (-k2,k3,p2), one planar face; G = G_t, G'_t' with the path
parameter symbolic (free ring slot), marked edge e1, e2, e3; local parts by the Stage 12 integrals.
Writes stage24/feynman_paths.json
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
import q1_analyze as QA
import q1_density_analyze as QDA
import ring
MK, MC, Exact = QP.MK, QP.MC, QP.Exact
NP, NF = MC.NP, MC.NF
T = ring.BASE[15]                                      # the free ring slot carries the path parameter
Q = MC.free.Q
Q2 = sum(x * x for x in Q)
kp = sp.symbols("k_p1 k_p2"); km = sp.symbols("k_m1 k_m2")


def pieces():
    out, checks = {}, {}
    for kind, d in QP.DATA.items():
        n = d["M"].shape[0]
        I_ = sp.eye(n)
        Pi, G0, M, h = d["Pi"], d["G0"], d["M"], d["h"]
        z = lambda A: all(sp.expand(x) == 0 for x in A)
        H = (Pi * G0 * Pi).applyfunc(sp.expand)
        X = (Pi * G0 * (I_ - Pi) + (I_ - Pi) * G0 * Pi).applyfunc(sp.expand)
        A0 = ((I_ - Pi) * G0 * (I_ - Pi)).applyfunc(sp.expand)
        Ah = (Q2 * h).applyfunc(sp.expand)
        c = {"Pi^2 = Pi": z(Pi * Pi - Pi), "[M,Pi] = 0": z(M * Pi - Pi * M), "H = GH": z(H - d["GH"]),
             "[M,h] = 1 - Pi": z(M * h + h * M - (I_ - Pi)), "G0 = H + X + A0": z(G0 - H - X - A0),
             "GS = H + Ah": z(d["GS"] - H - Ah)}
        t = sp.Symbol("t")
        for name, G in (("leg 1", H + A0 + (1 - t) * X), ("leg 2", H + (2 - t) * A0 + (t - 1) * Ah)):
            c[f"{name}: G_t^2 = 0"] = z((G * G).applyfunc(sp.expand))
            c[f"{name}: [M,G_t] = q^2"] = z((M * G + G * M - Q2 * I_).applyfunc(sp.expand))
        Gp = H + (1 - t) * Ah
        c["t': [M,G'] = q^2 - t' q^2 (1-Pi)"] = z((M * Gp + Gp * M - Q2 * I_ + t * Q2 * (I_ - Pi)).applyfunc(sp.expand))
        c["t': G'^2 = 0"] = z((Gp * Gp).applyfunc(sp.expand))
        checks[kind] = c
        out[kind] = {"H": H, "X": X, "A0": A0, "Ah": Ah}
    return out, checks


def install_keys(P):
    for kind, p in P.items():
        d = QP.DATA[kind]
        d["leg1"] = (p["H"] + p["A0"] + (1 - T) * p["X"]).applyfunc(sp.expand)
        d["leg2"] = (p["H"] + (2 - T) * p["A0"] + (T - 1) * p["Ah"]).applyfunc(sp.expand)
        d["twist"] = (p["H"] + (1 - T) * p["Ah"]).applyfunc(sp.expand)
        for name in ("H", "X", "A0", "Ah"):
            d["piece_" + name] = p[name]


def spinor_sub():
    """q_mu in terms of k_{+a}, k_{-a}"""
    eqs = [sp.Eq(kp[a], sum(MC.SIG[mu][0, a] * Q[mu] for mu in range(4))) for a in range(2)] + \
          [sp.Eq(km[a], sum(MC.SIG[mu][1, a] * Q[mu] for mu in range(4))) for a in range(2)]
    return sp.solve(eqs, Q, dict=True)[0]


def line_tables():
    """nonzero <x_a(k) x_b(-k)> for each piece and the heat kernel, both blocks, a <= b"""
    md = QP.PairModes()
    S = md.S
    E1 = MC.edge_space(md, 1)
    sub = spinor_sub()
    qsym = ring.BASE[:4]
    to_k = lambda e: sp.factor(sp.expand(e.subs(dict(zip(qsym, Q)), simultaneous=True).subs(sub, simultaneous=True)))
    tables = {}
    DG = {name: S.derivation(md.lifted(QP.DATA, "piece_" + name, ["k1", "-k1"])[0], 1) for name in ("H", "X", "A0", "Ah")}
    for kind, idx in MC.BLOCKS:
        for name in ("H", "X", "A0", "Ah", "heat"):
            rows = []
            for ia, ib in itertools.combinations_with_replacement(range(len(idx)), 2):
                a, b = idx[ia], idx[ib]
                F = S.mul({(md.idx["k1"] * NP + a,): Exact.const(1)}, {(md.idx["-k1"] * NP + b,): Exact.const(1)})
                if not F:
                    continue
                if name == "heat":
                    R = S.scale(-1, E1.laplacian(1)(F))
                else:
                    R = MC.physical_propagator(md, E1, DG[name], F)
                R = S.clean(R)
                if R:
                    (val,) = R.values()
                    rows.append([MC.NAMES[a], MC.NAMES[b], str(to_k(val.sym()))])
            tables[f"{kind} {name}"] = rows
    return tables


def triangle(X, Y, keys):
    """density triangle (one face), raw local parts per marked edge as polynomials in b, c, g, ybar and the path
    parameter; and the class per marked edge"""
    md = QP.PairModes()
    S = md.S
    B_ = 3
    md.colour.update({"k1": (0, B_), "-k1": (B_, 0), "k2": (1, B_), "-k2": (B_, 1), "k3": (2, B_), "-k3": (B_, 2),
                      "p1": (0, 1), "-p1": (1, 0), "p2": (1, 2), "-p2": (2, 1)})
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    O = S.mul(md.letter(X, "k1", ""), md.letter(Y, "-k3", ""))
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    I1, I2 = md.vertex(["-k1", "k2", "p1"]), md.vertex(["-k2", "k3", "p2"])
    table = MK.IntegralTable()
    proj = QP.projector(md)
    out = {"odd_source_eta": odd}
    for key in keys:
        DG = {e: S.derivation(md.lifted(QP.DATA, key, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)}
        parts = MK.triangle(md, edges, DG, O, I1, I2)
        res = {}
        for m, poly in parts.items():
            rat, lg, dv = {}, {}, {}
            for mono, cf in poly.items():
                r, l = table.integrate(cf, m)
                rat[mono] = rat.get(mono, Exact()) + r
                lg[mono] = lg.get(mono, Exact()) + l
                dv[mono] = dv.get(mono, Exact()) + table.integrate_divergence(cf, m)
            rat, lg, dv = S.clean(rat), S.clean(lg), S.clean(dv)
            cls = QDA.hol_class(QP.show(md, S.clean(proj(rat))))
            cls_l = QDA.hol_class(QP.show(md, S.clean(proj(lg))))
            res[m] = {"raw rational": QP.show(md, rat), "raw log(3/2)": QP.show(md, lg), "raw 1/eps": QP.show(md, dv),
                      "class rational": {" ".join(k): str(v) for k, v in cls.items()},
                      "class log(3/2)": {" ".join(k): str(v) for k, v in cls_l.items()}}
            # pointwise numerator (before integration) on projected holomorphic legs
            num = QDA.hol_class(QP.show(md, S.clean(proj(poly))))
            res[m]["projected numerator"] = {" ".join(k): str(v) for k, v in num.items()}
        out[key] = res
    return out


PIECES = ("H", "X", "A0", "Ah")
WEIGHTS = {"leg1 (t in [0,1])": {"H": "1", "X": "1 - t", "A0": "1", "Ah": "0"},
           "leg2 (t in [1,2])": {"H": "1", "X": "0", "A0": "2 - t", "Ah": "t - 1"},
           "twist (t' in [0,1])": {"H": "1", "X": "0", "A0": "0", "Ah": "1 - t'"}}


def piece_pairs(X, Y):
    """A_c[a,b]: the triangle with the heat kernel on e_c and the pieces a, b on the two other edges (in edge order)"""
    md = QP.PairModes()
    S = md.S
    B_ = 3
    md.colour.update({"k1": (0, B_), "-k1": (B_, 0), "k2": (1, B_), "-k2": (B_, 1), "k3": (2, B_), "-k3": (B_, 2),
                      "p1": (0, 1), "-p1": (1, 0), "p2": (1, 2), "-p2": (2, 1)})
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    O = S.mul(md.letter(X, "k1", ""), md.letter(Y, "-k3", ""))
    if S.parity(O) == 1:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    I1, I2 = md.vertex(["-k1", "k2", "p1"]), md.vertex(["-k2", "k3", "p2"])
    DGp = {(e, pc): S.derivation(md.lifted(QP.DATA, "piece_" + pc, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3) for pc in PIECES}
    table = MK.IntegralTable()
    proj = QP.projector(md)
    out = {}
    for m in (1, 2, 3):
        others = [e for e in (1, 2, 3) if e != m]
        for a, b in itertools.product(PIECES, repeat=2):
            DG = {m: DGp[(m, "H")], others[0]: DGp[(others[0], a)], others[1]: DGp[(others[1], b)]}
            poly = MK.triangle(md, edges, DG, O, I1, I2)[m]
            rat, lg = {}, {}
            for mono, cf in poly.items():
                r, l = table.integrate(cf, m)
                rat[mono] = rat.get(mono, Exact()) + r
                lg[mono] = lg.get(mono, Exact()) + l
            rat, lg = S.clean(rat), S.clean(lg)
            if not rat and not lg:
                continue
            cls = QDA.hol_class(QP.show(md, S.clean(proj(rat))))
            out[f"e{m} | e{others[0]}={a}, e{others[1]}={b}"] = {
                "raw rational": QP.show(md, rat), "raw log(3/2)": QP.show(md, lg),
                "class": {" ".join(k): str(v) for k, v in cls.items()}}
    return out


def tpoly(expr_str):
    """sympy expression of an engine coefficient string, with the path parameter named t"""
    e = sp.sympify(expr_str, locals={"I": sp.I, "unused": sp.Symbol("t")})
    return sp.expand(e)


def main():
    t0 = time.time()
    P, checks = pieces()
    install_keys(P)
    res = {"checks": checks}
    print("checks", json.dumps(checks, indent=0), f"[{time.time() - t0:.0f}s]", flush=True)
    res["line rules"] = line_tables()
    print("line tables", {k: len(v) for k, v in res["line rules"].items()}, f"[{time.time() - t0:.0f}s]", flush=True)
    tri = triangle("g", "be", ("leg1", "leg2", "twist"))
    res["Konishi triangle tr(phibar Psi)"] = tri
    # summary: t-dependence of raw parts and of classes
    summ = {}
    for key in ("leg1", "leg2", "twist"):
        for m in (1, 2, 3):
            r = tri[key][m]
            raw = [tpoly(e["coefficient"]) for e in r["raw rational"]] + [tpoly(e["coefficient"]) for e in r["raw log(3/2)"]]
            tdeg = max([sp.Poly(x, sp.Symbol("t")).degree() if x.has(sp.Symbol("t")) else 0 for x in raw] or [0])
            cls = {k: tpoly(v) for k, v in r["class rational"].items()}
            num = {k: tpoly(v) for k, v in r["projected numerator"].items()}
            summ[f"{key} e{m}"] = {"raw terms (rational, log)": [len(r["raw rational"]), len(r["raw log(3/2)"])],
                                   "raw 1/eps terms": len(r["raw 1/eps"]),
                                   "max degree of the raw part in the path parameter": tdeg,
                                   "class": {k: str(v) for k, v in cls.items()},
                                   "class independent of the path parameter": all(not v.has(sp.Symbol("t")) for v in cls.values()),
                                   "class log(3/2) part": r["class log(3/2)"],
                                   "projected numerator independent of the path parameter": all(not v.has(sp.Symbol("t")) for v in num.values())}
            print(key, m, summ[f"{key} e{m}"], flush=True)
    res["summary"] = summ
    res["path weights of the pieces"] = WEIGHTS
    res["Konishi triangle by pieces"] = piece_pairs("g", "be")
    print("piece pairs:", list(res["Konishi triangle by pieces"]), flush=True)
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(ROOT / "stage24" / "feynman_paths.json", "w"), indent=1, default=str)
    print("done", res["seconds"], "s")


if __name__ == "__main__":
    main()
