#!/usr/bin/env python3
"""Stage 34 / complex_rep, gap 4: one-loop operator counterterms with W, Wbar != 0 in the heat-kernel scheme (G0),
assembled from the unmarked graphs of cr_kernels.py, the bulk counterterms of cr_bulk.py and the counterterms of
s_0 O of cr_s0ct.py, for open-colour components and for gauge-invariant operators.

For the full local operator O = X^{cX} Y^{cY} (both attachments) and each output colour pair:
   A_O  = T_un(X Y) + (-1)^{|X||Y|} T_un(Y X) + (Q_un(X Y) + (-1)^{|X||Y|} Q_un(Y X))/2        [log(L/eps)]
   O^CT_1(eps) = A_O log(eps) - B_O/eps,   S^CT_1 = -A_S log(eps) + B_S/eps,   (s_0 O)^CT_1 = A_P log(eps) - B_P/eps
Three-counterterm relation (lem:composite-ct-trio, eq:three-ct-div-lock) at log(eps):
   (L)  M A_O + s^(1)(A_1) - {A_S, O}_0 - A_P = 0   (A_1: the 2->1 log, one letter; s^(1) its order-g/y/ybar
        classical variation onto two legs),
and at 1/eps:  (D) -M B_O + {B_S, O}_0 - div(cut) + B_P = 0  (all terms vanish here).
Gauge-invariant operators are sums of components; A_O is then fitted on the tree operators of the same family
(raw-field polynomials on the legs p1, p2) and the remainder is reported.
Units 1/(16 pi^2); engine conventions (C111), converted to C135 (g -> -g) in the README tables.
Usage: python3 ct_analysis.py NG NT   -> out/ct_analysis_NG{NG}NT{NT}.json
"""
import itertools, json, re, sys
import sympy as sp

import cr_engine as CE

E, Exact, MC = CE.E, CE.Exact, CE.MC
NP, NAMES = CE.NP, CE.NAMES
PAT = re.compile(r"(.+)\((-?\w+)\)")
LOC = {"I": sp.I, "sqrt": sp.sqrt, "log3_2": sp.Symbol("log3_2"), "log2": sp.Symbol("log2")}
for s_ in E.BASE:
    LOC[str(s_)] = s_
BC = {b: c for b, c in zip(E.BSYM, E.CSYM)}


def cstr(c):
    return f"{c[0]}{c[1]}"


def parse(md, entries, modemap=None, momsub=None):
    S = md.S
    out = {}
    for e in entries:
        coef = sp.sympify(e["coefficient"], locals=LOC)
        if momsub:
            coef = coef.subs(momsub, simultaneous=True)
        coef = sp.expand(coef)
        if coef == 0:
            continue
        acc = {(): Exact.const(1)}
        for lab in e["fields"]:
            if lab == "eta":
                gg = md.eta
            else:
                m = PAT.fullmatch(lab)
                name, mode = m.group(1), m.group(2)
                if modemap:
                    mode = modemap[mode]
                gg = md.idx[mode] * NP + NAMES.index(name)
            acc = S.mul(acc, {(gg,): Exact.const(1)})
        out = S.add(out, S.scale(Exact.const(coef), acc))
    return out


class Data:
    def __init__(self, NG, NT):
        self.NG, self.NT = NG, NT
        self.kern, self.bulk, self.s0 = {}, {}, {}

    def kernel(self, X, Y):
        k = (X, Y)
        if k not in self.kern:
            self.kern[k] = json.load(open(CE.OUT / f"kern_NG{self.NG}NT{self.NT}_{X}_{Y}.json"))
        return self.kern[k]

    def bulkdata(self, col):
        if col not in self.bulk:
            self.bulk[col] = json.load(open(CE.OUT / f"bulk_NG{self.NG}NT{self.NT}_{cstr(col)}.json"))
            # field-redefinition primitive G_S of the bulk log (bulk_redef.py: exact single-field rescalings)
            rp = CE.OUT / f"bulk_redef_NG{self.NG}NT{self.NT}_{cstr(col)}.json"
            if rp.exists():
                rd = json.load(open(rp))
                assert rd.get("check M G_S = A_S"), rp
                self.bulk[col]["G_A (M G_A = A)"] = rd.get("G_S (symmetric split)", rd["G_S (free parameters 0)"])
            else:
                self.bulk[col]["G_A (M G_A = A)"] = []
        return self.bulk[col]

    def s0ct(self, X, Y):
        k = (X, Y)
        if k not in self.s0:
            p = CE.OUT / f"s0ct_NG{self.NG}NT{self.NT}_{X}_{Y}.json"
            self.s0[k] = json.load(open(p)) if p.exists() else {"configs": {}}
        return self.s0[k]


def tree(md, X, cX, Y, cY, odd):
    """full tree operator X^{cX} Y^{cY} on the legs: {(cp1, cp2): poly}"""
    S = md.S
    out = {}
    for (m1, m2), (c1, c2) in ((("p1", "p2"), (cX, cY)), (("p2", "p1"), (cX, cY))):
        md.colour.update({m1: c1, "-" + m1: CE.rev(c1), m2: c2, "-" + m2: CE.rev(c2)})
        p = S.mul(CE.letter(md, X, m1), CE.letter(md, Y, m2))
        if odd:
            p = S.mul({(md.eta,): Exact.const(1)}, p)
        key = (c1, c2) if m1 == "p1" else (c2, c1)
        out[key] = S.add(out.get(key, {}), p)
    return out


def var_one_leg(md, S, poly, m0):
    """s^(1)(poly) for a one-letter polynomial at mode -p0 of colour m0: two-leg output {(c1, c2): poly}"""
    out = {}
    md.colour.update({"-p0": m0, "p0": CE.rev(m0)})
    for c1, c2 in itertools.product(CE.colours(), repeat=2):
        if not CE.trace_nonzero([CE.rev(m0), c1, c2]):
            continue
        md.colour.update({"p1": c1, "-p1": CE.rev(c1), "p2": c2, "-p2": CE.rev(c2)})
        I3 = CE.vertex(md, ["p0", "p1", "p2"])
        if I3:
            r = E.keep_external(md, E.cut(md, "p0", I3, poly), ["p1", "p2"])
            if r:
                out[(c1, c2)] = S.add(out.get((c1, c2), {}), r)
    return out


def solve_one_leg_primitive(md, S, poly):
    """Y with M Y = poly on the single leg -p0, Y a combination of single generators at -p0 with coefficients
    polynomial of degree <= 1 in the momentum b + c; returns Y or None"""
    M0 = E.free_derivation(md, ["-p0"])
    base = md.idx["-p0"] * CE.NP
    P = [b + c for b, c in zip(E.BSYM, E.CSYM)]
    mons = [sp.Integer(1)] + P
    par = S.parity(poly)
    cands = [f for f in range(CE.NP) if (CE.MC.PARITY[f] + 1) % 2 == par % 2 or True]
    unknowns, images = [], []
    for f in cands:
        img = S.clean(M0({(base + f,): Exact.const(1)}))
        if not img:
            continue
        for mo in mons:
            unknowns.append((f, mo))
            images.append(S.scale(Exact.const(mo), img))
    a = sp.symbols(f"u0:{len(unknowns)}")
    keys = set(poly) | {k for im in images for k in im}
    eqs = []
    for k in keys:
        e = sp.expand(sum(a[i] * images[i].get(k, Exact()).sym() for i in range(len(images))) - poly.get(k, Exact()).sym())
        if e != 0:
            eqs += sp.Poly(e, *E.BSYM, *E.CSYM).coeffs()
    sol = sp.solve(eqs, a, dict=True)
    if not sol:
        return None
    sol = sol[0]
    Yp = {}
    for i, (f, mo) in enumerate(unknowns):
        cf = sp.expand(sp.sympify(sol.get(a[i], 0)).subs({x: 0 for x in a}))
        if cf != 0:
            Yp = S.add(Yp, {(base + f,): Exact.const(sp.expand(cf * mo))})
    if not Yp and poly:
        return None
    return Yp


def component(md, D, X, Y, cX, cY):
    """per output colour pair: A_O, B_O (full operator), {A_S,O}, {B_S,O}, A_P, B_P, M A_O, locks; 2->1 logs"""
    S = md.S
    sgn = -1 if (CE.LETTER_PARITY[X] and CE.LETTER_PARITY[Y]) else 1
    odd = (CE.LETTER_PARITY[X] + CE.LETTER_PARITY[Y]) % 2 == 1
    kxy = D.kernel(X, Y)["configs"][f"{cstr(cX)}|{cstr(cY)}"]
    kyx = D.kernel(Y, X)["configs"][f"{cstr(cY)}|{cstr(cX)}"]
    A, B, cutdiv, one = {}, {}, {}, {}

    def acc(dst, key, poly, f=1):
        dst[key] = S.add(dst.get(key, {}), S.scale(Exact.const(f), poly))
    for kern, f in ((kxy, 1), (kyx, sgn)):
        for oc, rec in kern["outputs"].items():
            if oc.startswith("B1"):
                acc(one, oc, parse(md, rec.get("B1 unmarked log(L/eps)", [])), sp.Rational(f, 2))
                continue
            c1, c2 = [tuple(int(ch) for ch in part) for part in oc.split("|")]
            if "unmarked log(L/eps) T G0" in rec or "unmarked log(L/eps) Q G0" in rec:
                acc(A, (c1, c2), parse(md, rec.get("unmarked log(L/eps) T G0", [])), f)
                acc(A, (c1, c2), parse(md, rec.get("unmarked log(L/eps) Q G0", [])), sp.Rational(f, 2))
            else:
                # older runs store T + Q together; the quartic bubble vanishes on two matter letters (no vertex
                # of S_4 carries two phi or a fermion), so the combined entry is T alone there
                assert CE.LETTER_KIND[X] == "matter" and CE.LETTER_KIND[Y] == "matter", (X, Y)
                acc(A, (c1, c2), parse(md, rec.get("unmarked log(L/eps) A_O G0", [])), f)
            acc(B, (c1, c2), parse(md, rec.get("unmarked 1/eps B_O G0", [])), f)
            acc(cutdiv, (c1, c2), parse(md, rec.get("T raw 1/eps G0", [])), f)
    M = E.free_derivation(md, ["p1", "p2"])
    O = tree(md, X, cX, Y, cY, odd)
    # contact terms with the bulk counterterms
    contA, contB, contG = {}, {}, {}
    for (c1, c2), poly in O.items():
        for i, col in ((1, c1), (2, c2)):
            bd = D.bulkdata(col)
            mm = {"p1": f"p{i}", "-p1": f"-p{i}"}
            ms = None if i == 1 else BC
            AS = parse(md, bd["G_log(L/eps)_coefficient_A"], mm, ms)
            BS = parse(md, bd["G_1/eps_coefficient_B"], mm, ms)
            GS = parse(md, bd.get("G_A (M G_A = A)", []), mm, ms)
            acc(contA, (c1, c2), E.cut(md, f"p{i}", AS, poly))
            acc(contB, (c1, c2), E.cut(md, f"p{i}", BS, poly))
            acc(contG, (c1, c2), E.cut(md, f"p{i}", GS, poly))
    # classical variation (order g, y, ybar) of the 2 -> 1 log counterterm A_1 (one letter at -p0): two-leg output
    var1 = {}
    for oc, poly in one.items():
        poly = S.clean(poly)
        if not poly:
            continue
        m0 = tuple(int(ch) for ch in oc.split("|")[1])
        md.colour.update({"-p0": m0, "p0": CE.rev(m0)})
        for c1, c2 in itertools.product(CE.colours(), repeat=2):
            if not CE.trace_nonzero([CE.rev(m0), c1, c2]):
                continue
            md.colour.update({"p1": c1, "-p1": CE.rev(c1), "p2": c2, "-p2": CE.rev(c2)})
            I3 = CE.vertex(md, ["p0", "p1", "p2"])
            if I3:
                acc(var1, (c1, c2), E.keep_external(md, E.cut(md, "p0", I3, poly), ["p1", "p2"]))
    # eom reduction of the 2 -> 1 log: A_1 = M Y_1 with Y_1 one letter; then O^CT - s_0(Y_1) has the two-leg log
    # A_O - s^(1)(Y_1) and no one-leg part
    varY, Yprims = {}, {}
    for oc, poly in one.items():
        poly = S.clean(poly)
        if not poly:
            continue
        m0 = tuple(int(ch) for ch in oc.split("|")[1])
        md.colour.update({"-p0": m0, "p0": CE.rev(m0)})
        Y1 = solve_one_leg_primitive(md, S, poly)
        Yprims[oc] = Y1
        if Y1:
            for k2, v in var_one_leg(md, S, Y1, m0).items():
                acc(varY, k2, v)
    s0 = D.s0ct(X, Y)["configs"].get(f"{cstr(cX)}|{cstr(cY)}")
    AP, BP = {}, {}
    if s0:
        for oc, rec in s0["outputs"].items():
            c1, c2 = [tuple(int(ch) for ch in part) for part in oc.split("|")]
            acc(AP, (c1, c2), parse(md, rec.get("A_P log(L/eps)", [])))
            acc(BP, (c1, c2), parse(md, rec.get("B_P 1/eps", [])))
    keys = set(A) | set(contA) | set(AP) | set(B) | set(contB) | set(BP) | set(var1) | set(varY)
    rows = {}
    for k in keys:
        a, ca, ap = S.clean(A.get(k, {})), S.clean(contA.get(k, {})), S.clean(AP.get(k, {}))
        b, cb, bp_, cd = S.clean(B.get(k, {})), S.clean(contB.get(k, {})), S.clean(BP.get(k, {})), S.clean(cutdiv.get(k, {}))
        cg = S.clean(contG.get(k, {}))
        # field-redefinition part of the operator log: X = +-{G_S, O} with M X = {A_S, O}
        # the relative sign is fixed where {A_S,O} != 0 (odd letters: -1); where {A_S,O} = 0 (phibar-only operators)
        # the lock leaves it open and the same uniform sign -1 is used, since {G_S,-} is a derivation (checked)
        sg = -1 if not S.clean(S.add(M(cg), ca)) else (1 if not S.clean(S.sub(M(cg), ca)) else 0)
        Ahat = S.clean(S.sub(a, S.scale(sg, cg))) if sg else None
        # (the intrinsic lock reads M Ahat + s^(1)(A_1) = A_P)
        v1 = S.clean(var1.get(k, {}))
        L = S.clean(S.sub(S.sub(S.add(M(a), v1), ca), ap))
        Dl = S.clean(S.add(S.sub(S.add(S.scale(-1, M(b)), cb), cd), bp_))
        rows[k] = {"A_O": a, "B_O": b, "{A_S,O}": ca, "A_P": ap, "M A_O": S.clean(M(a)), "lock L residual": L,
                   "lock D residual": Dl, "O tree": S.clean(O.get(k, {})),
                   "{G_S,O} (field redefinition, M{G_S,O} = sign*{A_S,O})": cg,
                   "sign": {1: {(): Exact.const(1)}, -1: {(): Exact.const(-1)}, 0: {}}[sg],
                   "Ahat_O = A_O - sign{G_S,O} (intrinsic log)": Ahat if Ahat is not None else {},
                   "M Ahat_O + s^(1)A_1 - A_P": S.clean(S.sub(S.add(M(Ahat), v1), ap)) if Ahat is not None else {(): Exact.const(1)},
                   "s^(1)(A_1) (classical variation of the 2->1 log)": v1,
                   "Ahat'_O = Ahat_O - s^(1)(Y_1) (eom-reduced, no one-leg part)": S.clean(S.sub(Ahat, S.clean(varY.get(k, {})))) if Ahat is not None else {},
                   "M Ahat' - A_P": S.clean(S.sub(M(S.clean(S.sub(Ahat, S.clean(varY.get(k, {}))))), ap)) if Ahat is not None else {(): Exact.const(1)}}
    for oc, Y1 in Yprims.items():
        rows.setdefault(("Y1", oc), {})["Y_1 (M Y_1 = A_1)"] = Y1 if Y1 is not None else {}
        rows[("Y1", oc)]["solvable"] = {(): Exact.const(1)} if Y1 is not None else {}
    return rows, {k: S.clean(v) for k, v in one.items()}, s0 is not None


OPS = None


def operators(NG, NT):
    a = NG
    gi = range(NG)
    return {
        "K_Q = phibar_{Q_i} psihat^{Q_i}": [("g", (a, i), "be", (i, a), -1) for i in gi],
        "K_Qt = phibar_{Qt_i} psihat^{Qt_i}": [("g", (i, a), "be", (a, i), -1) for i in gi],
        "K_S = phibar_S psihat^S": [("g", (a, a), "be", (a, a), -1)],
        "Konishi K = phibar_I psihat^I": [("g", (a, i), "be", (i, a), -1) for i in gi] +
                                         [("g", (i, a), "be", (a, i), -1) for i in gi] + [("g", (a, a), "be", (a, a), -1)],
        "B = K_Q - K_Qt (u(1)_B current)": [("g", (a, i), "be", (i, a), -1) for i in gi] +
                                           [("g", (i, a), "be", (a, i), 1) for i in gi],
        "Mbar = phibar_{Q_i} phibar_{Qt_i}": [("g", (a, i), "g", (i, a), 1) for i in gi],
        "phibar_S^2": [("g", (a, a), "g", (a, a), 1)],
        "psihat^{Q_i} psihat^{Qt_i}": [("be", (i, a), "be", (a, i), 1) for i in gi],
        "phibar_{Q_i} psihat^{Qt_i}... (u(1)_B-charged, not gauge invariant: control)": [("g", (a, 0), "be", (a, 0), -1)],
    }


def run(NG, NT):
    CE.configure(NG, NT)
    md = CE.BlockPairModes()
    S = md.S
    D = Data(NG, NT)
    res = {"NG": NG, "NT": NT, "components": {}, "operators": {}}
    comp_cache = {}
    for name, comps in operators(NG, NT).items():
        total, one_total = {}, {}
        lockL, lockD, have_s0, lockH, eom_ok = True, True, True, True, True
        for X, cX, Y, cY, w in comps:
            key = (X, cX, Y, cY)
            if key not in comp_cache:
                comp_cache[key] = component(md, D, X, Y, cX, cY)
            rows, one, hs = comp_cache[key]
            have_s0 &= hs
            ck = f"{X}{cstr(cX)} {Y}{cstr(cY)}"
            res["components"][ck] = {
                (f"Y1 {k[1]}" if k[0] == "Y1" else f"{cstr(k[0])}|{cstr(k[1])}"): {t: CE.show(md, v) for t, v in r.items() if v}
                for k, r in rows.items()}
            res["components"][ck]["2->1 log(L/eps) (one output letter at -p0)"] = {k: CE.show(md, v) for k, v in one.items() if v}
            for k, r in rows.items():
                if k[0] == "Y1":
                    eom_ok &= bool(r["solvable"])
                    continue
                lockL &= not r["lock L residual"]
                lockD &= not r["lock D residual"]
                lockH &= not r["M Ahat' - A_P"]
                for t in ("A_O", "{A_S,O}", "A_P", "O tree", "Ahat_O = A_O - sign{G_S,O} (intrinsic log)",
                          "{G_S,O} (field redefinition, M{G_S,O} = sign*{A_S,O})",
                          "Ahat'_O = Ahat_O - s^(1)(Y_1) (eom-reduced, no one-leg part)"):
                    total.setdefault(k, {}).setdefault(t, {})
                    total[k][t] = S.add(total[k][t], S.scale(Exact.const(w), r[t]))
            for k, v in one.items():
                one_total[k] = S.add(one_total.get(k, {}), S.scale(Exact.const(w), v))
        # fit A_O on the tree operators of the family (sum over the listed operators' trees)
        res["operators"][name] = {
            "lock (L) M A_O - {A_S,O} - A_P = 0 on every component": lockL if have_s0 else "A_P not computed",
            "lock (D) at 1/eps": lockD if have_s0 else "B_P not computed",
            "2->1 logs are M-exact one-letter terms (A_1 = M Y_1)": eom_ok,
            "M Ahat' = A_P (eom-reduced intrinsic log)": lockH if have_s0 else "A_P not computed",
            "Ahat' by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["Ahat'_O = Ahat_O - s^(1)(Y_1) (eom-reduced, no one-leg part)"])) for k, v in total.items() if S.clean(v["Ahat'_O = Ahat_O - s^(1)(Y_1) (eom-reduced, no one-leg part)"])},
            "A_O by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["A_O"])) for k, v in total.items() if S.clean(v["A_O"])},
            "{A_S,O} by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["{A_S,O}"])) for k, v in total.items() if S.clean(v["{A_S,O}"])},
            "Ahat_O = A_O - {G_S,O} by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["Ahat_O = A_O - sign{G_S,O} (intrinsic log)"])) for k, v in total.items() if S.clean(v["Ahat_O = A_O - sign{G_S,O} (intrinsic log)"])},
            "{G_S,O} by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["{G_S,O} (field redefinition, M{G_S,O} = sign*{A_S,O})"])) for k, v in total.items() if S.clean(v["{G_S,O} (field redefinition, M{G_S,O} = sign*{A_S,O})"])},
            "O tree by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["O tree"])) for k, v in total.items() if S.clean(v["O tree"])},
            "A_P by output colours": {f"{cstr(k[0])}|{cstr(k[1])}": CE.show(md, S.clean(v["A_P"])) for k, v in total.items() if S.clean(v["A_P"])},
            "2->1 log by output colour": {k: CE.show(md, S.clean(v)) for k, v in one_total.items() if S.clean(v)},
        }
        print(name, res["operators"][name]["lock (L) M A_O - {A_S,O} - A_P = 0 on every component"],
              res["operators"][name]["lock (D) at 1/eps"], "eom", eom_ok, "M Ahat'=A_P", lockH, flush=True)
    CE.dump(CE.OUT / f"ct_analysis_NG{NG}NT{NT}.json", res)
    return res


if __name__ == "__main__":
    NG, NT = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 3)
    run(NG, NT)
