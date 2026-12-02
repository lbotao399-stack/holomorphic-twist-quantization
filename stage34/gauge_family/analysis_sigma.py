#!/usr/bin/env python3
"""Stage 34 / gauge_family, analysis: s_1 and the three composite-operator counterterms on two-letter operators
across the covariant gauge family, assembled as  X(sigma) = X(1) [stage31] + delta X(sigma) [this folder].

Per pair, on the bilinear (two-leg) output, exactly, for symbolic sigma:
  (L)   log lock      M A_O(s) - {A_S(s), O}_0 = A_P(s)             [eq. three-ct-div-lock at log(eps)]
  (D)   1/eps lock    -M B_O(s) + {B_S(s), O}_0 - div(cut)(s) + B_P(s) = 0
  (dL),(dD)  the same identities for the sigma-dependent parts alone
  (Z)   closure       M s_1^s O = 0 (s_0-closed O at the bilinear level; every pair here has M O = 0 and
                      (s_1 s_0 O)^(2) = 0, checked for the non-closed ones with s0ct_sigma.py --cut)
  (C)   class         Pi Pi (s_1^s O - s_1^1 O) = 0, each transcendental part
  (U)   transport     s_1^s O - s_1^1 O = M U_s(O), U_s = K(s_1^s O - s_1^1 O) (tensor homotopy), checked
with s_1^s O = cut graphs(s) - {F_1(s), O}_0 (QME-restoring finite bulk counterterm -F_1, minimal operator scheme).
Usage: python3 analysis_sigma.py [pair tags ...]   e.g. g_be c1_c2 ; default: all opsig_*_matter.json
"""
import glob, json, re, sys
from pathlib import Path
import sympy as sp

import sigma_engine as SE
import holo_exact as HX
from sigma_engine import E, Exact, OUT, dump, rename, SIG
from op_sigma import OpModes, MODES

ROOT = SE.ROOT
S31 = ROOT / "stage31" / "oneloop" / "out"
PAT = re.compile(r"(.+)\((-?\w+)\)")
LOGS = [sp.Symbol("log2"), sp.Symbol("log3_2"), sp.Symbol("log4_3"), sp.Symbol("log5_4")]
LOCALS = {"I": sp.I, "sqrt": sp.sqrt, "sigma": SIG}
for L in LOGS:
    LOCALS[str(L)] = L
for s in E.BASE:
    if str(s) != "unused":
        LOCALS[str(s)] = s
PARTS = ["rat"] + [str(L) for L in LOGS]


def gen_of(md, label, modemap=None):
    if label == "eta":
        return md.eta
    m = PAT.fullmatch(label)
    name, mode = m.group(1), m.group(2)
    if modemap:
        mode = modemap[mode]
    return md.idx[mode] * E.NP + E.NAMES.index(name)


def parse(md, entries, modemap=None, momsub=None, part="rat", zero=None):
    S = md.S
    out = {}
    for e in entries:
        coef = sp.sympify(e["coefficient"].replace("unused", "sigma"), locals=LOCALS)
        if zero:
            coef = coef.subs(zero)
        if momsub:
            coef = coef.subs(momsub, simultaneous=True)
        coef = sp.expand(coef)
        if part == "rat":
            coef = sp.expand(coef.subs({L: 0 for L in LOGS}))
        elif part == "any":
            assert not (set(LOGS) & coef.free_symbols), e
        else:
            coef = sp.expand(coef.coeff(LOCALS[part]))
        if coef == 0:
            continue
        acc = {(): Exact.const(1)}
        for lab in e["fields"]:
            acc = S.mul(acc, {(gen_of(md, lab, modemap),): Exact.const(1)})
        out = S.add(out, S.scale(Exact.const(coef), acc))
    return out


def placed(md, entries, i, zero=None, part="any"):
    if i == 1:
        return parse(md, entries, {"p1": "p1", "-p1": "-p1"}, None, part, zero)
    return parse(md, entries, {"p1": "p2", "-p1": "-p2"}, {b: c for b, c in zip(E.BSYM, E.CSYM)}, part, zero)


def contact(md, entries, O, zero=None, part="any"):
    S = md.S
    out = {}
    for i in (1, 2):
        out = S.add(out, E.cut(md, f"p{i}", placed(md, entries, i, zero, part), O))
    return out


def load(path):
    return json.load(open(path)) if Path(path).exists() else None


def base_file(kind, tag):
    """stage31 output, or the base run of this folder"""
    for p in (S31 / f"{kind}_{tag}.json", OUT / "base" / f"{kind}_{tag}.json"):
        if p.exists():
            return json.load(open(p))
    return None


def at_sigma(md, poly, val):
    """evaluate an engine polynomial at sigma = val (exact)"""
    S = md.S
    out = {}
    for m, c in poly.items():
        v = Exact.const(sp.expand(c.sym().subs(SIG, val)))
        if v:
            out[m] = v
    return out


def QP_projector(md):
    """stage24 projector pi onto representative generators, for the modes p1, p2 of this md"""
    S = md.S
    image = {g: {g: Exact.const(1)} for g in range(S.n)}
    for mode in ("p1", "p2"):
        base = md.idx[mode] * E.NP
        sub = dict(zip(E.MC.free.Q, md.momS[mode]))
        for kind, indices in E.MC.BLOCKS:
            pi = SE.DATA[kind]["pi"].subs(sub, simultaneous=True)
            for j, gj in enumerate(indices):
                img = {}
                for col in range(8):
                    if pi[col, j] != 0:
                        img[base + SE.QP.REP[(kind, col)]] = Exact.const(sp.expand(pi[col, j]))
                image[base + gj] = img
    return S.automorphism(image)


def has_sigma(poly):
    return any(SIG in c.sym().free_symbols for c in poly.values())


def analyse(X, dX, Y, dY, theory="matter", zero=None, label=None):
    tag = f"{X}{dX}_{Y}{dY}_{theory}"
    md = OpModes(MODES)
    S = md.S
    O = md.operator(X, dX, Y, dY, "p1", "p2")
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    M = E.free_derivation(md, ["p1", "p2"])
    base = base_file("op", tag)
    b0 = base_file("s0ct", tag)
    dl = load(OUT / f"opsig_{tag}.json")
    ds = load(OUT / f"s0sig_{tag}.json")
    bulk0 = json.load(open(S31 / "step0_bubbles_matter.json"))
    bulkd = load(OUT / "bulksig_matter.json")
    bulkp = load(OUT / "bulkpost_matter.json")
    assert base and b0 and dl and ds and bulkd and bulkp, (tag, bool(base), bool(b0), bool(dl), bool(ds), bool(bulkd))
    z = zero
    res = {"pair": [X, dX, Y, dY], "theory": theory, "restriction": label or "y, ybar formal", "odd": odd}
    chk = {}
    # ---- counterterms
    A_O = S.add(parse(md, base["unmarked_log(L/eps)_A_O"], part="any", zero=z), parse(md, dl["delta_A_O_log[all]"], part="any", zero=z))
    dA_O = parse(md, dl["delta_A_O_log[all]"], part="any", zero=z)
    B_O = S.add(parse(md, base["unmarked_1/eps_B_O"], part="any", zero=z), parse(md, dl["delta_B_O_1/eps[all]"], part="any", zero=z))
    dB_O = parse(md, dl["delta_B_O_1/eps[all]"], part="any", zero=z)
    A_P = S.add(parse(md, b0["(s0O)_log(L/eps)_A_P"], part="any", zero=z), parse(md, ds["delta_A_P_log[all]"], part="any", zero=z))
    dA_P = parse(md, ds["delta_A_P_log[all]"], part="any", zero=z)
    B_P = S.add(parse(md, b0["(s0O)_1/eps_B_P"], part="any", zero=z), parse(md, ds["delta_B_P_1/eps[all]"], part="any", zero=z))
    dB_P = parse(md, ds["delta_B_P_1/eps[all]"], part="any", zero=z)
    AS_c = S.add(contact(md, bulk0["G_log(L/eps)_coefficient_A"], O, z), contact(md, bulkd["delta_A_S_log(L/eps)[all]"], O, z))
    dAS_c = contact(md, bulkd["delta_A_S_log(L/eps)[all]"], O, z)
    BS_c = S.add(contact(md, bulk0["G_1/eps_coefficient_B"], O, z), contact(md, bulkd["delta_B_S_1/eps[all]"], O, z))
    dBS_c = contact(md, bulkd["delta_B_S_1/eps[all]"], O, z)
    cdiv = S.add(parse(md, base["cut_1/eps"], part="any", zero=z), parse(md, dl["delta_cut_1/eps[all]"], part="any", zero=z))
    dcdiv = parse(md, dl["delta_cut_1/eps[all]"], part="any", zero=z)
    Lres = S.sub(S.sub(M(A_O), AS_c), A_P)
    chk["(L) M A_O - {A_S,O} = A_P  (all sigma)"] = not Lres
    chk["(dL) sigma part: M dA_O - {dA_S,O} = dA_P"] = not S.sub(S.sub(M(dA_O), dAS_c), dA_P)
    Dres = S.add(S.sub(S.add(S.scale(-1, M(B_O)), BS_c), cdiv), B_P)
    chk["(D) -M B_O + {B_S,O} - div(cut) + B_P = 0  (all sigma)"] = not Dres
    chk["(dD) sigma part of (D)"] = not S.add(S.sub(S.add(S.scale(-1, M(dB_O)), dBS_c), dcdiv), dB_P)
    res["residual_L"] = SE.show(md, Lres)
    res["residual_D"] = SE.show(md, Dres)
    res["O^CT log coefficient A_O(sigma)"] = SE.show(md, A_O)
    res["delta A_O (sigma part)"] = SE.show(md, dA_O)
    res["delta A_O class D (dG lines)"] = SE.show(md, parse(md, dl["delta_A_O_log[D]"], part="any", zero=z))
    res["delta A_O class I (d_susy insertions)"] = SE.show(md, parse(md, dl["delta_A_O_log[I]"], part="any", zero=z))
    res["O^CT 1/eps B_O(sigma)"] = SE.show(md, B_O)
    res["(s0O)^CT log A_P(sigma)"] = SE.show(md, A_P)
    res["delta A_P"] = SE.show(md, dA_P)
    res["(s0O)^CT 1/eps B_P(sigma)"] = SE.show(md, B_P)
    res["{A_S(sigma), O}"] = SE.show(md, AS_c)
    res["delta {A_S, O}"] = SE.show(md, dAS_c)
    res["M A_O(sigma)"] = SE.show(md, M(A_O))
    # ---- s_1
    s1 = {}
    ds1 = {}
    for part in PARTS:
        cutp = S.add(parse(md, base["cut_finite"], part=part, zero=z), parse(md, dl["delta_cut_finite[all]"], part=part, zero=z))
        dcutp = parse(md, dl["delta_cut_finite[all]"], part=part, zero=z)
        Fb = contact(md, bulk0.get("F_rat" if part == "rat" else f"F_{part}", []), O, z) if part in ("rat", "log2") else {}
        dF = contact(md, bulkp.get(f"delta_F_{part}", []), O, z)
        s1[part] = S.sub(S.sub(cutp, Fb), dF)
        ds1[part] = S.sub(dcutp, dF)
        res[f"s_1 O (sigma) [{part}]"] = SE.show(md, s1[part])
        res[f"delta s_1 O [{part}]"] = SE.show(md, ds1[part])
        res[f"delta {{F_1, O}} [{part}]"] = SE.show(md, dF)
    chk["(Z) M s_1^sigma O = 0 (all parts)"] = all(not M(v) for v in s1.values())
    hs = HX.HoloSolver(md, ["p1", "p2"])
    proj = QP_projector(md)
    okC, okU, okE = True, True, True
    for p, v in ds1.items():
        if not v:
            continue
        if S.clean(M(v)):
            okC = okU = okE = False
            res[f"delta s_1 not M-closed [{p}]: M(delta s_1)"] = SE.show(md, S.clean(M(v)))
            continue
        U, cls, ok = hs.primitive(v)
        okC &= not cls
        okE &= ok
        okU &= not S.clean(S.sub(M(U), v))
        res[f"transport U_sigma(O) [{p}]"] = SE.show(md, U)
        res[f"Pi-image of delta s_1 [{p}] (D_H-exact part allowed)"] = SE.show(md, S.clean(proj(v)))
    chk["(C) cohomology class of delta s_1 = 0 (all parts; holo_exact)"] = okC
    chk["(U) delta s_1 = M U_sigma with U_sigma local (exact identity)"] = okU and okE
    cls_full = {}
    for p, v in s1.items():
        if v and not S.clean(M(v)):
            _, c, ok = hs.primitive(v)
            cls_full[p] = c
            res[f"cohomology class of s_1^sigma O [{p}]"] = SE.show(md, c)
    chk["(C') class of s_1^sigma: no sigma, no logs"] = all(not has_sigma(c) for c in cls_full.values()) and \
        all(not c for p, c in cls_full.items() if p != "rat")
    res["Pi-image of s_1^sigma O at sigma=1 (rational; stage31 'class')"] = SE.show(md, at_sigma(md, S.clean(proj(s1["rat"])), 1))
    res["checks"] = chk
    res["delta s_1 nonzero"] = any(bool(v) for v in ds1.values())
    res["delta O^CT log nonzero"] = bool(dA_O)
    return res


PAIRS = [("c", "", "c", ""), ("c", "", "b", ""), ("c", "", "g", ""), ("c", "", "be", ""), ("b", "", "b", ""),
         ("b", "", "g", ""), ("b", "", "be", ""), ("g", "", "g", ""), ("g", "", "be", ""), ("be", "", "be", ""),
         ("c", "1", "c", "2"), ("c", "1", "c", ""), ("c", "1", "b", ""), ("c", "1", "g", ""), ("c", "1", "be", "")]

EXTRA = [("g", "1", "be", "", "gauge"), ("g", "", "be", "1", "gauge")]

if __name__ == "__main__":
    want = sys.argv[1:]
    allres = []
    for X, dX, Y, dY, th in EXTRA:
        t = f"{X}{dX}_{Y}{dY}"
        if want and t not in want:
            continue
        if (OUT / f"opsig_{t}_{th}.json").exists() and (OUT / f"s0sig_{t}_{th}.json").exists():
            r = analyse(X, dX, Y, dY, th, {E.YSYM: 0, E.YBSYM: 0}, "W = Wbar = 0 (gauge)")
            allres.append(r)
            print(t, th, json.dumps(r["checks"]), flush=True)
    for X, dX, Y, dY in PAIRS:
        t = f"{X}{dX}_{Y}{dY}"
        if want and t not in want:
            continue
        if not (OUT / f"opsig_{t}_matter.json").exists():
            print("missing", t)
            continue
        for zero, lab in ((None, "y, ybar formal"), ({E.YSYM: 0, E.YBSYM: 0}, "W = Wbar = 0")):
            try:
                r = analyse(X, dX, Y, dY, "matter", zero, lab)
            except AssertionError as err:
                print("incomplete", t, err)
                break
            allres.append(r)
            print(t, lab, json.dumps(r["checks"]), "ds1:", r["delta s_1 nonzero"], "dA_O:", r["delta O^CT log nonzero"],
                  flush=True)
    dump(OUT / ("analysis_sigma.json" if not want else f"analysis_sigma_{'_'.join(want)}.json"), allres)
