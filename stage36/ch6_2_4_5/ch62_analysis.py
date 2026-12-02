#!/usr/bin/env python3
"""Stage 36 / audit Ch6-2: assemble the standard-gauge one-loop data of ch62_op.py / ch62_s0ct.py for two-letter
operators with holomorphic derivatives and check, exactly, on the two-leg output (order g^2):

  (P)   cut graphs carry no log(eps) (asserted inside allorders.py) -- their 1/eps^k parts are listed per line;
  (L)   log lock      M A_O + s^(1)(A_1) - {A_S, O}_0 = A_P                       (eq. three-ct-two-leg)
  (D)   1/eps lock   -M B_O - s^(1)(B_1) + {B_S, O}_0 - div_1(cut) + B_P = 0     (eq. three-ct-div-lock at 1/eps)
  (D2)  1/eps^2 lock -M B2_O - s^(1)(B2_1) - div_2(cut) + B2_P = 0             (same at 1/eps^2)
  (K)   {F_1, O}_0 = 0 (finite QME-restoring counterterm of stage31), so s_1 O = finite part of the cut graphs;
  (C)   class(G0) = class(GS) (projector pi on both legs) and no log(3/2) in the class;
  (T)   transport R_G0 - R_GS = M U with U = K(R_G0 - R_GS) local (tensor homotopy), all log(3/2) inside U;
  (S)   per attachment, class(GS) = i^n <f>_{R_1} class(GS at (0,0))  with the simplex density f of eq. all-deriv-shift
        (att1: X -> (1-r1) b + (1-r1-r2) c, Y -> r1 b + (r1+r2) c; att2: the two densities exchanged).
Bulk data A_S, B_S, F_1: stage31/oneloop/out/step0_bubbles_matter.json at y = ybar = 0.
Usage: python3 ch62_analysis.py  (all patterns found in out/)  -> out/ch62_analysis.json
"""
from pathlib import Path
import glob, json, re, sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402
import analysis_ops as AO  # noqa: E402
from step13_operator import OpModes  # noqa: E402

QP, MC, Exact = E.QP, E.MC, E.Exact
SIG = MC.SIG
B4, C4 = E.BSYM, E.CSYM
bp, bm, cp, cm = sp.symbols("bp1 bp2"), sp.symbols("bm1 bm2"), sp.symbols("cp1 cp2"), sp.symbols("cm1 cm2")


def hol_sub(V, plus, minus):
    eqs = [sp.Eq(plus[a], sum(SIG[mu][0, a] * V[mu] for mu in range(4))) for a in range(2)] + \
          [sp.Eq(minus[a], sum(SIG[mu][1, a] * V[mu] for mu in range(4))) for a in range(2)]
    sol = sp.solve(eqs, V, dict=True)[0]
    return {v: sol[v].subs({minus[0]: 0, minus[1]: 0}) for v in V}


HOL = {**hol_sub(B4, bp, bm), **hol_sub(C4, cp, cm)}
r1, r2 = sp.symbols("r1 r2")


def avg_R1(f):
    return sp.expand(2 * sp.integrate(sp.integrate(sp.expand(f), (r2, 0, 1 - r1)), (r1, 0, 1)))


def density(dX, dY, att):
    left = lambda a: (1 - r1) * bp[a] + (1 - r1 - r2) * cp[a]
    right = lambda a: r1 * bp[a] + (r1 + r2) * cp[a]
    fX, fY = (left, right) if att == 1 else (right, left)
    f = sp.Integer(1)
    for d in dX:
        f *= fX(int(d) - 1)
    for d in dY:
        f *= fY(int(d) - 1)
    return f


def vertex(md, triple, sectors):
    md.active = list(triple) + [md.negof[m] for m in triple]
    V = MC.vertices(md, triple)
    md.active = list(md.modes)
    out = {}
    for key in sectors:
        out = md.S.add(out, V[key])
    return out


def fields_of(md, poly):
    return sorted({" ".join(x for x in md.describe(m) if x != "eta") for m, c in poly.items() if c})


def hol_class(md, poly):
    """{fields: sympy coefficient with holomorphic external momenta}"""
    out = {}
    for m, c in poly.items():
        v = sp.expand(c.sym().subs(HOL, simultaneous=True))
        if v != 0:
            out[" ".join(md.describe(m))] = v
    return out


def P(md, entries, part="all"):
    return AO.parse_poly(md, entries or [], part=part)


def collect_cut(md, r, k, part="all", atts=(1, 2)):
    S = md.S
    acc = {}
    for i in atts:
        for m in (1, 2, 3):
            ent = r["cut triangles"].get(f"att{i} cut{m}", {}).get(f"eps^-{k}", [])
            acc = S.add(acc, P(md, ent, part))
    if atts == (1, 2):
        acc = S.add(acc, P(md, r["Q cut bubbles"].get(f"eps^-{k}", []), part))
    return S.clean(acc)


def s1_one_letter(md, polys, sectors):
    """s^(1) on a one-letter functional at -p0 (colour E00 or E11): {S_3(p1, p2, p0), A(-p0)}, two legs p1, p2"""
    S = md.S
    out = {}
    for col, A in polys.items():
        if not A:
            continue
        c = (int(col[0]), int(col[1]))
        md.colour.update({"p1": (0, 1), "-p1": (1, 0), "p2": (1, 0), "-p2": (0, 1), "p0": c, "-p0": c})
        V3 = vertex(md, ["p1", "p2", "p0"], sectors)
        out = S.add(out, E.keep_external(md, E.cut(md, "p0", V3, A), ["p1", "p2"]))
    return S.clean(out)


def analyse(tag):
    X, dX, Y, dY, theory = re.fullmatch(r"([a-z]+)(\d*)_([a-z]+)(\d*)_(gauge|matter)", tag).groups()
    r0 = json.load(open(HERE / "out" / f"op_G0_{tag}.json"))
    s0p = HERE / "out" / f"s0ct_G0_{tag}.json"
    rSp = HERE / "out" / f"op_GS_{tag}.json"
    md = OpModes()
    S = md.S
    sectors = tuple(r0["sectors"])
    O = md.tree_operator(X, dX, Y, dY, "p1", "p2")
    if r0["odd_source_eta"]:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    M = E.free_derivation(md, ["p1", "p2"])
    d, zero = AO.bulk(theory)
    res = {"pair": [X, dX, Y, dY], "theory": {"gauge": "gauge (adjoint chiral multiplet, W = Wbar = 0), gl(2)",
                                             "matter": "adjoint chiral multiplet with W = y tr phi^3/3, Wbar = ybar tr phibar^3/3, gl(2)"}[theory],
           "cut parts cross-checked against stage12": r0.get("all cut parts cross-checked (k = 0, 1)")}
    chk = {}
    # ---------------- divergent parts of the cut graphs, line by line
    kmax = max([int(k.split("^-")[1]) for v in r0["cut triangles"].values() for k in v] + [0])
    div = {}
    for k in range(1, kmax + 1):
        per = {}
        for i in (1, 2):
            for m in (1, 2, 3):
                ent = r0["cut triangles"].get(f"att{i} cut{m}", {}).get(f"eps^-{k}", [])
                if ent:
                    per[f"att{i} cut{m}"] = ent
        q = r0["Q cut bubbles"].get(f"eps^-{k}", [])
        if q:
            per["quartic bubble"] = q
        div[f"eps^-{k}"] = per
        res[f"cut graphs 1/eps^{k}: per line (before summing)"] = {kk: len(v) for kk, v in per.items()}
        res[f"cut graphs 1/eps^{k}: total"] = E.show(md, collect_cut(md, r0, k))
    res["max power of 1/eps in a cut graph"] = kmax
    # ---------------- counterterms
    A_O, B_O, B2_O = (P(md, r0["unmarked_log(L/eps)_A_O"]), P(md, r0["unmarked_1/eps_B_O"]),
                      P(md, r0["unmarked_1/eps^2_B2_O"]))
    A1 = {c: P(md, r0[f"2to1_unmarked_log_A_1_{c}"]) for c in ("00", "11")}
    B1 = {c: P(md, r0[f"2to1_unmarked_1/eps_B_1_{c}"]) for c in ("00", "11")}
    B21 = {c: P(md, r0[f"2to1_unmarked_1/eps^2_{c}"]) for c in ("00", "11")}
    s1A1, s1B1, s1B21 = (s1_one_letter(md, A1, sectors), s1_one_letter(md, B1, sectors),
                         s1_one_letter(md, B21, sectors))
    AS = AO.contact(md, d["G_log(L/eps)_coefficient_A"], O, zero)
    BS = AO.contact(md, d["G_1/eps_coefficient_B"], O, zero)
    cut1, cut2 = collect_cut(md, r0, 1), collect_cut(md, r0, 2)
    res["A_O fields"], res["A_1 (one letter) fields"] = fields_of(md, A_O), {c: fields_of(md, v) for c, v in A1.items()}
    res["B_O fields"], res["B2_O fields"] = fields_of(md, B_O), fields_of(md, B2_O)
    res["{A_S,O} fields"], res["{B_S,O} fields"] = fields_of(md, AS), fields_of(md, BS)
    res["s^(1)(A_1) fields"] = fields_of(md, s1A1)
    res["A_O"], res["A_1"] = E.show(md, A_O), {c: E.show(md, v) for c, v in A1.items()}
    if s0p.exists():
        s = json.load(open(s0p))
        A_P, B_P, B2_P = (P(md, s["(s0O)_log(L/eps)_A_P"]), P(md, s["(s0O)_1/eps_B_P"]),
                          P(md, s.get("(s0O)_1/eps^2_B2_P", [])))
        res["A_P fields"], res["B_P fields"], res["B2_P fields"] = (fields_of(md, A_P), fields_of(md, B_P),
                                                                     fields_of(md, B2_P))
        res["A_P"] = E.show(md, A_P)
        L = S.clean(S.sub(S.sub(S.add(M(A_O), s1A1), AS), A_P))
        D1 = S.clean(S.add(S.sub(S.sub(S.add(S.scale(-1, M(B_O)), BS), s1B1), cut1), B_P))
        D2 = S.clean(S.add(S.sub(S.sub(S.scale(-1, M(B2_O)), s1B21), cut2), B2_P))
        chk["(L) M A_O + s1(A_1) - {A_S,O} = A_P"] = not L
        chk["(D) -M B_O - s1(B_1) + {B_S,O} - div1(cut) + B_P = 0"] = not D1
        chk["(D2) -M B2_O - s1(B2_1) - div2(cut) + B2_P = 0"] = not D2
        Lnoa1 = S.clean(S.sub(S.sub(M(A_O), AS), A_P))
        chk["(L without s1(A_1)) holds"] = not Lnoa1
        res["residuals"] = {"L": E.show(md, L), "D": E.show(md, D1), "D2": E.show(md, D2)}
    # ---------------- finite part, class, transport, simplex
    K1 = AO.contact(md, d.get("F_rat", []), O, zero)
    chk["(K) {F_1, O} = 0"] = not S.clean(K1)
    R0r, R0l = collect_cut(md, r0, 0, "rat"), collect_cut(md, r0, 0, "log3_2")
    proj = QP.projector(md)
    cl0r, cl0l = S.clean(proj(R0r)), S.clean(proj(R0l))
    chk["(C) class of s_1 O (G0) free of log(3/2)"] = not cl0l
    res["class s_1 O (G0), holomorphic legs"] = {k: str(sp.factor(v)) for k, v in hol_class(md, cl0r).items()}
    res["M(s_1 O) (G0) fields"] = fields_of(md, S.clean(S.add(M(R0r), M(R0l))))
    res["s_1 O raw (G0) has log(3/2)"] = bool(R0l)
    if rSp.exists():
        rS = json.load(open(rSp))
        RSr, RSl = collect_cut(md, rS, 0, "rat"), collect_cut(md, rS, 0, "log3_2")
        for k in range(1, 4):
            chk[f"(P) GS cut graphs: no 1/eps^{k} in the total"] = not collect_cut(md, rS, k)
        clSr = S.clean(proj(RSr))
        chk["(C) class(G0) = class(GS)"] = not S.clean(S.sub(cl0r, clSr)) and not S.clean(proj(RSl))
        Kt = E.homotopy_K(md, ["p1", "p2"])
        for part, D in (("rat", S.clean(S.sub(R0r, RSr))), ("log3_2", S.clean(S.sub(R0l, RSl)))):
            chk[f"(T) M(R_G0 - R_GS) = 0 ({part})"] = not S.clean(M(D))
            chk[f"(T) pi pi (R_G0 - R_GS) = 0 ({part})"] = not S.clean(proj(D))
            U = S.clean(Kt(D))
            chk[f"(T) R_G0 - R_GS = M U, U = K(R_G0 - R_GS) ({part})"] = not S.clean(S.sub(M(U), D))
            res[f"U fields ({part})"] = fields_of(md, U)
            res[f"U ({part})"] = E.show(md, U)
        # simplex moments per attachment against the (0,0) run
        base = HERE / "out" / f"op_GS_{X}_{Y}_{theory}.json"
        if base.exists() and (dX or dY):
            rb = json.load(open(base))
            n = len(dX) + len(dY)
            for i in (1, 2):
                cl_i = hol_class(md, S.clean(proj(collect_cut(md, rS, 0, "rat", atts=(i,)))))
                cl_0 = hol_class(md, S.clean(proj(collect_cut(md, rb, 0, "rat", atts=(i,)))))
                fac = sp.expand(sp.I ** n * avg_R1(density(dX, dY, i)))
                keys = set(cl_i) | set(cl_0)
                ok = all(sp.expand(cl_i.get(k, 0) - fac * cl_0.get(k, 0)) == 0 for k in keys)
                chk[f"(S) att{i}: class(GS) = i^n <f>_R1 class(GS, (0,0))"] = ok
                res[f"(S) att{i} simplex factor i^n <f>"] = str(sp.factor(fac))
                res[f"(S) att{i} class"] = {k: str(sp.factor(v)) for k, v in cl_i.items()}
    res["checks"] = chk
    return res


if __name__ == "__main__":
    tags = sys.argv[1:] or sorted({Path(p).stem.replace("op_G0_", "") for p in glob.glob(str(HERE / "out" / "op_G0_*.json"))})
    allres = []
    for t in tags:
        r = analyse(t)
        allres.append(r)
        print("==", t, json.dumps(r["checks"]), flush=True)
        print("   max 1/eps power in cut graphs:", r["max power of 1/eps in a cut graph"], "| A_O:", r["A_O fields"],
              "| A_P:", r.get("A_P fields"), "| s1(A_1):", r["s^(1)(A_1) fields"], flush=True)
    (HERE / "out" / "ch62_analysis.json").write_text(json.dumps(allres, indent=1, default=str) + "\n")
