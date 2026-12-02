#!/usr/bin/env python3
"""Stage 33 one-loop product check, step 2: assemble Phi_2^(1)(A, K), test s-exactness, compare with the
predicted primitive.  Reads out/kern_*.json (kernels.py) and out/conventions.json (conventions.py).

A = tr(phibar phibar), K = tr(phibar Psi) in the engine's matrix variables (= -A_art, -K_art, so Phi_2 and the
bilinear primitive are the same for the article's operators).  Every number is a coefficient of 1/(16 pi^2).

Part E (engine data, exact):
  E1 colour factorization: single-attachment kernel(config) = D(config) * kernel(B), D = tr([Z,X~][W,Y~]);
     the crossed structure has coefficient 0; (phibar, phibar) kernel identically 0 (raw, both gauges);
  E2 the single-attachment open kernel reproduces the independent traced Stage 31 run op_g_be_gauge (G0, both
     attachments, gl(2), colours E01, E10):  traced = (-2N tr(ZW) + 2 trZ trW) * (single + swapped);
  E3 transport: Delta = raw(G0) - raw(GS) has Q_lin Delta = 0, class 0, Delta = Q_lin U with U = h2 Delta;
  E4 no 1/eps, no log(3/2) in the class, class(G0) = class(GS), quartic and 2->1 bubbles zero.
Part T (twisted, explicit sl(2) and sl(3)):
  T1 pi Phi_2 from the engine kernel; T2 the same from the article's printed kernel eq:all-16-general;
  T3 d_1[K] (Konishi) vs eq:konishi-norm; T4 solve s x = pi Phi_2 on all three-letter words (one c, two gamma,
  derivatives d_{+1} d_{+2}); kernel of s there, and its exact part; T5 the predicted primitive (ring.tex
  ex-check) and the LLC triangle: s(pred) + pi Phi_2 = 0 ?
Writes out/analysis.json.
"""
from pathlib import Path
from fractions import Fraction as Fr
import itertools, json, re, sys
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
sys.path.insert(0, str(HERE))
import ol_engine as E  # noqa: E402
from q1_analyze import SUB, bp, cp  # noqa: E402  (stage24 on sys.path via ol_engine)
import q1_transport as QT  # noqa: E402
import twisted as TW  # noqa: E402

OUT = HERE / "out"
MC = E.MC
g = sp.Symbol("g")
LOC = {"I": sp.I, "sqrt": sp.sqrt, "g": g, "log3_2": sp.Symbol("log3_2")}
for s_ in E.BASE:
    LOC[str(s_)] = s_
B4, C4 = E.BSYM, E.CSYM
PAT = re.compile(r"(.+)\((-?\w+)\)")
PARITY = {n: MC.PARITY[i] for i, n in enumerate(E.NAMES)}
report = {}


def parse(entries):
    out = {}
    for e in entries:
        key = tuple(e["fields"])
        out[key] = sp.expand(out.get(key, 0) + sp.sympify(e["coefficient"], locals=LOC))
    return {k: v for k, v in out.items() if v != 0}


def eqd(a, b, fa=1, fb=1):
    keys = set(a) | set(b)
    return all(sp.expand(fa * a.get(k, 0) - fb * b.get(k, 0)) == 0 for k in keys)


def Emat(i, j, N):
    m = sp.zeros(N)
    m[i, j] = 1
    return m


def colour_factors(cfg):
    N = cfg["N"]
    Xt, Yt = Emat(*cfg["X"][::-1], N), Emat(*cfg["Y"][::-1], N)
    Z, W = Emat(*cfg["p1"], N), Emat(*cfg["p2"], N)
    com = lambda a, b: a * b - b * a
    return (com(Z, Xt) * com(W, Yt)).trace(), (com(W, Xt) * com(Z, Yt)).trace()


def load(X, Y, cfg):
    p = OUT / f"kern_{X}_{Y}_{cfg}.json"
    return json.load(open(p)) if p.exists() else None


PARTS = [("triangle_raw", "rational"), ("triangle_raw", "log(3/2)"), ("triangle_raw", "1/eps"),
         ("triangle_class", "rational"), ("triangle_class", "log(3/2)")]

# ======================================================================================== Part E
from kernels import CONFIGS  # noqa: E402

E1 = {}
for X, Y in (("g", "be"), ("be", "g"), ("g", "g")):
    ref = load(X, Y, "B")
    rows = {}
    for cfg in CONFIGS:
        r = load(X, Y, cfg)
        if r is None:
            continue
        D, Cr = colour_factors(CONFIGS[cfg])
        ok = True
        for key in ("G0", "GS"):
            for a, b in PARTS:
                ok &= eqd(parse(r["gauges"][key][a][b]), parse(ref["gauges"][key][a][b]), 1, D)
            for b in ("quartic_bubble_cut_finite", "quartic_bubble_cut_1/eps", "2to1_bubble_cut_finite",
                      "2to1_bubble_cut_1/eps"):
                ok &= not r["gauges"][key][b]
        rows[cfg] = {"D": int(D), "crossed": int(Cr), "kernel = D * kernel(B), all parts, both gauges": ok}
    allzero = all(not load(X, Y, c)["gauges"][k][a][b] for c in CONFIGS if load(X, Y, c)
                  for k in ("G0", "GS") for a, b in PARTS)
    E1[f"{X},{Y}"] = {"configs": rows, "identically zero": allzero}
report["E1 colour factorization"] = E1
assert all(v["kernel = D * kernel(B), all parts, both gauges"] for p in E1.values() for v in p["configs"].values())
assert E1["g,g"]["identically zero"]

# single-attachment kernel per unit D, config B
KB = load("g", "be", "B")
single = {k: {pb: parse(KB["gauges"][k]["triangle_raw"][pb]) for pb in ("rational", "log(3/2)")} for k in ("G0", "GS")}


def swap(poly):
    """F(p1) G(p2) eta -> G(p1) F(p2) eta with b <-> c and the Grassmann sign"""
    out = {}
    bc = {**{b: c for b, c in zip(B4, C4)}, **{c: b for b, c in zip(B4, C4)}}
    for k, v in poly.items():
        f1, f2 = PAT.fullmatch(k[0]).group(1), PAT.fullmatch(k[1]).group(1)
        sign = -1 if (PARITY[f1] and PARITY[f2]) else 1
        nk = (f"{f2}(p1)", f"{f1}(p2)") + k[2:]
        out[nk] = sp.expand(out.get(nk, 0) + sign * v.subs(bc, simultaneous=True))
    return out


# E2: Stage 31 traced run
st31 = json.load(open(ROOT / "stage31" / "oneloop" / "out" / "op_g_be_gauge.json"))
traced = parse(st31["cut_finite"])
L32 = LOC["log3_2"]
mine = {}
for pb, fac in (("rational", 1), ("log(3/2)", L32)):
    for src in (single["G0"][pb], swap(single["G0"][pb])):
        for k, v in src.items():
            mine[k] = sp.expand(mine.get(k, 0) + v * fac)
Ztr = -2 * 2 * 1 + 2 * 0 * 0      # -2N tr(E01 E10) + 2 tr(E01) tr(E10), N = 2
report["E2 Stage 31 traced Konishi run reproduced"] = {
    "relation": "traced(G0) = (-2N tr(ZW) + 2 trZ trW) * [single + swapped], (Z,W) = (E01,E10): factor -4",
    "equal": eqd(traced, mine, 1, Ztr), "traced terms": len(traced)}
assert report["E2 Stage 31 traced Konishi run reproduced"]["equal"]

# E3: transport between the gauges
E3 = {}
for pb in ("rational", "log(3/2)"):
    ent = lambda k: KB["gauges"][k]["triangle_raw"][pb]
    D_ = QT.S.sub(QT.poly(ent("G0")), QT.poly(ent("GS")))
    U = QT.S.clean(QT.H2(D_))
    E3[pb] = {"Delta terms": len(D_), "Q_lin Delta = 0": not QT.S.clean(QT.Qext(D_)),
              "class of Delta = 0": not QT.S.clean(QT.proj(D_)), "Q_lin U = Delta": not QT.S.sub(QT.S.clean(QT.Qext(U)), D_),
              "U": QT.QP.show(QT.md, U)}
report["E3 transport G0 -> GS on the open kernel (per unit D)"] = E3
assert all(v["Q_lin Delta = 0"] and v["class of Delta = 0"] and v["Q_lin U = Delta"] for v in E3.values())

# E4: class
cls = {k: parse(KB["gauges"][k]["triangle_class"]["rational"]) for k in ("G0", "GS")}
assert not KB["gauges"]["G0"]["triangle_class"]["log(3/2)"] and not KB["gauges"]["GS"]["triangle_raw"]["log(3/2)"]
assert eqd(cls["G0"], cls["GS"]) and eqd(cls["GS"], single["GS"]["rational"])
assert list(cls["GS"]) == [("c(p1)", "c(p2)", "eta")]
r_full = cls["GS"][("c(p1)", "c(p2)", "eta")]
r_hol = sp.factor(sp.expand(r_full.subs(SUB, simultaneous=True)))
kappa = sp.expand(-r_hol)          # s_1(O) = -(eta coefficient) for odd O; output c c is even
# anti-holomorphic remainder of the split-gauge raw output (M-exact: d_{-a} c = M V_{-a})
report["E4 class"] = {
    "class(G0) == class(GS) == raw(GS)": True,
    "raw(GS) coefficient of c(p1) c(p2) eta, per unit D": str(r_full),
    "holomorphic class r (bp_a = b_{+a}, cp_a = c_{+a})": str(r_hol),
    "kernel kappa = -r  [s_1(phibar_ij Psi_kl) = kappa * tr([c',E_ji][c'',E_lk]), units g^2/16pi^2 incl.]": str(kappa),
    "no 1/eps, no log(3/2) in the class, quartic and 2->1 bubbles zero": True}

# E5: split gauge, chain level: raw(GS) - iota(holomorphic class) is Q_lin-exact (anti-holomorphic momenta only)
SIGM = MC.SIG
hol_of = {bp[a]: sum(SIGM[mu][0, a] * B4[mu] for mu in range(4)) for a in range(2)}
hol_of.update({cp[a]: sum(SIGM[mu][0, a] * C4[mu] for mu in range(4)) for a in range(2)})
iota_cls = [{"fields": ["c(p1)", "c(p2)", "eta"], "coefficient": str(sp.expand(r_hol.subs(hol_of, simultaneous=True)))}]
Dp = QT.S.sub(QT.poly(KB["gauges"]["GS"]["triangle_raw"]["rational"]), QT.poly(iota_cls))
Up = QT.S.clean(QT.H2(Dp))
report["E5 split gauge: raw - iota(class)"] = {
    "terms": len(Dp), "class 0": not QT.S.clean(QT.proj(Dp)), "Q_lin U' = raw - iota(class)": not QT.S.sub(QT.S.clean(QT.Qext(Up)), Dp),
    "U'": QT.QP.show(QT.md, Up)}
assert report["E5 split gauge: raw - iota(class)"]["class 0"] and report["E5 split gauge: raw - iota(class)"]["Q_lin U' = raw - iota(class)"]

# ======================================================================================== Part T
P = sp.Poly(kappa, *bp, *cp)
kterms = [(mon, coef) for mon, coef in P.terms()]          # mon = (i1, j1, i2, j2)
CONST = sp.sqrt(2) * sp.I * g**2


def rat(x):
    x = sp.nsimplify(sp.expand(x))
    assert x.is_Rational, x
    return Fr(int(x.p), int(x.q))


def twisted_analysis(N):
    A = TW.Alg(N)
    d = A.dim
    Bm = A.B
    res = {"N": N, "dim": d}
    gam = A.field("g", (0, 0))
    # ---- T1: pi Phi_2 from the engine kernel, local operator 2 sum kappa(-i d, -i d) tr([c',gamma][c'',gamma])
    Phi = {}
    for (i1, j1, i2, j2), coef in kterms:
        c1, c2 = A.field("c", (i1, j1)), A.field("c", (i2, j2))
        tr = A.trace(A.matmul(A.comm(c1, gam, 1, 0), A.comm(c2, gam, 1, 0)))
        val = 2 * coef * (-sp.I) ** (i1 + j1 + i2 + j2) / CONST
        Phi = TW.padd(Phi, TW.pscale(tr, rat(val)))
    res["pi Phi_2 (engine), units sqrt2 i g^2/16pi^2: number of monomials"] = len(Phi)
    # closed form: pi Phi_2 = -(sqrt2 i g^2/2) tr([d_a c, gamma][d^a c, gamma])  (engine c, units 1/16pi^2)
    clo = TW.padd(A.trace(A.matmul(A.comm(A.field("c", (1, 0)), gam, 1, 0), A.comm(A.field("c", (0, 1)), gam, 1, 0))),
                  A.trace(A.matmul(A.comm(A.field("c", (0, 1)), gam, 1, 0), A.comm(A.field("c", (1, 0)), gam, 1, 0))), -1)
    res["T1 pi Phi_2 = -(sqrt2 i g^2/2) tr([d_a c_eng, gamma][d^a c_eng, gamma])"] = (TW.padd(Phi, TW.pscale(clo, Fr(-1, 2)), -1) == {})
    # ---- structure constants in the basis B (article: T_A = B_a, [T_B,T_C] = -C^A_BC T_A, kappa = -tr)
    Binv = sp.Matrix([[sum(Bm[a][i][j] * Bm[b][j][i] for i in range(N) for j in range(N)) for b in range(d)]
                      for a in range(d)])                     # tr(B_a B_b)
    kap = -Binv
    kapinv = kap.inv()

    def comp(M):                                               # M = sum M^a B_a
        rhs = sp.Matrix([sum(Bm[a][i][j] * M[j][i] for i in range(N) for j in range(N)) for a in range(d)])
        return list(Binv.solve(rhs))
    Cst = [[[0] * d for _ in range(d)] for _ in range(d)]      # Cst[a][b][c] = C^a_bc
    for b_ in range(d):
        for c_ in range(d):
            m = TW.mmul(Bm[b_], Bm[c_])
            m2 = TW.mmul(Bm[c_], Bm[b_])
            comm = [[m[i][j] - m2[i][j] for j in range(N)] for i in range(N)]
            v = comp(comm)
            for a in range(d):
                Cst[a][b_][c_] = -v[a]
    # adjoint t_A = i C : (t_A)^I_J = i C^I_AJ ; T(adj) = tr_adj(t_A t_B) / kappa_AB
    tadj = [[[sp.I * Cst[I][Ad][J] for J in range(d)] for I in range(d)] for Ad in range(d)]
    Tadj = {sp.nsimplify(sum(tadj[a][I][J] * tadj[b][J][I] for I in range(d) for J in range(d)) / kap[a, b])
            for a in range(d) for b in range(d) if kap[a, b] != 0}
    res["T(adj) relative to kappa = -tr"] = [str(t) for t in Tadj]
    # ---- T2: pi Phi_2 from the article's printed kernel eq:all-16-general (c_art = -c_eng twice: no sign)
    # Phi_art = (i sqrt2 g^2/2) kappa^{XY} (t_C)^K_X (t_E)^I_K (d_a c^C d^a c^E) phibar_Y phibar_I,
    # phibar_Y = kappa_YZ phibar^Z;  (t_C t_E) = -C^K_CX C^I_EK  ->  rational part -1/2 C^K_CX C^I_EK kappa_IJ ...
    PhiArt = {}
    for Cc, Ee, Xx, Jj in itertools.product(range(d), repeat=4):
        coef = 0
        for K_ in range(d):
            for I_ in range(d):
                if Cst[K_][Cc][Xx] and Cst[I_][Ee][K_] and kap[I_, Jj]:
                    coef += Cst[K_][Cc][Xx] * Cst[I_][Ee][K_] * kap[I_, Jj]
        if coef == 0:
            continue
        coef = Fr(-1, 2) * rat(coef)
        for (dc1, dc2, sgn) in (((1, 0), (0, 1), 1), ((0, 1), (1, 0), -1)):
            m = TW.pmul(TW.pmul({(("c", Cc) + dc1,): Fr(1)}, {(("c", Ee) + dc2,): Fr(1)}),
                        TW.pmul({(("g", Xx, 0, 0),): Fr(1)}, {(("g", Jj, 0, 0),): Fr(1)}))
            PhiArt = TW.padd(PhiArt, TW.pscale(m, sgn * coef))
    res["T2 engine pi Phi_2 == article kernel eq:all-16-general (all colour components)"] = (TW.padd(Phi, PhiArt, -1) == {})
    # ---- T3: d_1[K]: s_1 K_eng = -2N sum kappa(-i d,-i d) tr(c' c'') ; expected (i sqrt2 g^2 N/2)(tr d1c d2c - tr d2c d1c)
    sK = {}
    for (i1, j1, i2, j2), coef in kterms:
        tr = A.trace(A.matmul(A.field("c", (i1, j1)), A.field("c", (i2, j2))))
        sK = TW.padd(sK, TW.pscale(tr, rat(-2 * N * coef * (-sp.I) ** (i1 + j1 + i2 + j2) / CONST)))
    t12 = TW.padd(A.trace(A.matmul(A.field("c", (1, 0)), A.field("c", (0, 1)))),
                  A.trace(A.matmul(A.field("c", (0, 1)), A.field("c", (1, 0)))), -1)
    Tval = list(Tadj)[0]
    # expected s_1 K_art = (i sqrt2 g^2) T(adj) kappa_AB lbar^A lbar^B, kappa lbar lbar = -tr(lbar lbar) = -1/4 tr(dc dc);
    # s_1 K_eng = - s_1 K_art  ->  (i sqrt2 g^2) T/4 (tr d1c d2c - tr d2c d1c)
    expect = TW.pscale(t12, rat(Tval / 4))
    res["T3 d_1[K_art] = +i sqrt2 g^2/16pi^2 T(adj) tr(lbar_a lbar^a) (eq:konishi-norm)"] = (TW.padd(sK, expect, -1) == {})
    # ---- T4: candidate primitives: all single-trace words in one c, two gamma, derivatives d_{+1} d_{+2}
    words, labels = [], []
    for slot1, slot2 in itertools.product(range(3), repeat=2):
        ders = [[0, 0], [0, 0], [0, 0]]
        ders[slot1][0] += 1
        ders[slot2][1] += 1
        for order in ((0, 1, 2), (0, 2, 1)):
            mats = [A.field("c", ders[0]), A.field("g", ders[1]), A.field("g", ders[2])]
            M = A.matmul(A.matmul(mats[order[0]], mats[order[1]]), mats[order[2]])
            w = A.trace(M)
            name = "tr(" + " ".join(["c", "g", "g'"][o] + f"[{ders[o][0]}{ders[o][1]}]" for o in order) + ")"
            words.append(w)
            labels.append(name)
    # independent subset
    basis_idx = []
    for i, w in enumerate(words):
        sol, null, rk = TW.solve([words[j] for j in basis_idx] + [w], {})
        if rk == len(basis_idx) + 1:
            basis_idx.append(i)
    W = [words[i] for i in basis_idx]
    Wl = [labels[i] for i in basis_idx]
    cache = {}
    sW = [A.s(w, cache) for w in W]                           # s/g with s gamma = -g[c,gamma], s c = -g c c
    # s x = pi Phi_2 :  x = (sqrt2 i g) sum a_k W_k  =>  sum a_k sW_k = Phi (units sqrt2 i g^2)
    sol, null, rk = TW.solve(sW, Phi)
    res["T4 V3 = span of 3-letter words: dimension"] = len(W)
    res["T4 V3 basis"] = Wl
    res["T4 s-exact: solution exists"] = sol is not None
    res["T4 rank of s on V3"] = rk
    res["T4 dim ker(s|V3) (s-closed primitives)"] = len(null)
    res["T4 particular solution x = sqrt2 i g/16pi^2 * sum a_k W_k"] = {Wl[k]: str(a) for k, a in enumerate(sol) if a} if sol else None
    res["T4 kernel basis"] = [{Wl[k]: str(a) for k, a in enumerate(v) if a} for v in null]
    # exact part of the kernel: s of two-letter words tr(d gamma d gamma)
    two = [A.trace(A.matmul(A.field("g", (1, 0)), A.field("g", (0, 1)))),
           A.trace(A.matmul(A.field("g", (1, 1)), A.field("g", (0, 0))))]
    s2 = [A.s(w, cache) for w in two]
    ex_rank = TW.solve([x for x in s2 if x], {})[2] if any(s2) else 0
    res["T4 dim of s(two-letter words) inside ker(s|V3)"] = ex_rank
    # ---- T5: the prediction  pi{A,K} = -i sqrt2 (g/32pi^2) tr(gamma [d_a c_eng, d^a gamma])   (ring.tex, C111 -> engine)
    def trg(dc, dg):
        return A.trace(A.matmul(gam, A.comm(A.field("c", dc), A.field("g", dg), 1, 0)))
    Wllc = TW.padd(trg((1, 0), (0, 1)), trg((0, 1), (1, 0)), -1)   # tr(gamma[d_a c, d^a gamma])
    sL = A.s(Wllc, cache)
    # pred = -(i sqrt2 g/2) Wllc [units 1/16pi^2]; s(pred) = -(i sqrt2 g^2/2) sL  ->  in units sqrt2 i g^2: -1/2 sL
    res["T5 s(pred) + pi Phi_2 = 0 (Phi_2 = -s{A,K} with the ring.tex primitive)"] = (TW.padd(TW.pscale(sL, Fr(-1, 2)), Phi) == {})
    # best coefficient: alpha with s(alpha * Wllc) = -pi Phi_2 (alpha in units sqrt2 i g/16pi^2)
    solL, nullL, rkL = TW.solve([sL], TW.pscale(Phi, -1))
    res["T5 LLC structure alone solves s x = -pi Phi_2"] = solL is not None
    res["T5 alpha: pi{A,K} = alpha * sqrt2 i g/16pi^2 * tr(gamma[d_a c_eng, d^a gamma])"] = str(solL[0]) if solL else None
    # -x - pred in ker?  (x from T4)
    if sol:
        x = TW.lincomb(W, sol)                                  # units sqrt2 i g
        diff = TW.padd(TW.pscale(x, -1), TW.pscale(Wllc, Fr(1, 2)))   # -x - pred/(sqrt2 i g), pred/(sqrt2 i g) = -(1/2)Wllc
        res["T5 -x - pred is s-closed"] = (A.s(diff, cache) == {})
        dsol = TW.solve(W, diff)[0]
        res["T5 -x - pred in the basis"] = {Wl[k]: str(a) for k, a in enumerate(dsol) if a} if dsol else "not in V3"
    res["T5 s(tr(gamma[d_a c, d^a gamma])) (units g), sample"] = TW.fmt(sL, 6)
    res["pi Phi_2 sample (units sqrt2 i g^2/16pi^2)"] = TW.fmt(Phi, 6)
    return res


for N in (2, 3):
    report[f"T sl({N})"] = twisted_analysis(N)
    print(json.dumps(report[f"T sl({N})"], indent=1, default=str)[:4000], flush=True)

(OUT / "analysis.json").write_text(json.dumps(report, indent=1, default=str) + "\n")
print(json.dumps({k: v for k, v in report.items() if not k.startswith("T ")}, indent=1, default=str)[:3000])
