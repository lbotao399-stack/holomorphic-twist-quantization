#!/usr/bin/env python3
"""Stage 31, Steps 1-4 at one loop: assemble s_1 on two-letter operators from out/op_*.json (step13_operator.py)
and the bulk bilinear data out/step0_bubbles_*.json (step0_bubbles.py), and check, exactly, on the bilinear
(two-leg, order g^2) output:

  (L)  log lock      M(A_O) = {A_S, O}_0                (eq. three-ct-div-lock at log(eps), (s_0 O)^CT = 0)
  (D)  1/eps lock    -M(B_O) + {B_S, O}_0 = div(cut)     (same lemma at 1/eps)
  (Z)  closure       M(s_1 O)^(2) = 0, s_1 O = cut_finite - {F_1, O}_0 (QME-restoring S^CT_fin = -F_1)
  (C)  class         Pi(p1)Pi(p2) s_1 O, compared with Stage 24 (stage24/out/q1_*.json, s_1 = -engine)
  (K)  contact term  {F_1, O}_0 (expected 0: F_1 has only fields V, phi, phibar; letters carry no conjugates)

Here A_O, B_O are the log(L/eps) and 1/eps coefficients of the unmarked graphs through O, A_S, B_S those of the
bulk bilinear graphs G (S^CT_1 = -A_S log eps + B_S/eps), F_1 the bilinear primitive of the QME defect.
For theory 'gauge' the bulk data are the 'matter' data at y = ybar = 0.
Usage: python3 analysis_ops.py [list of op json files]  (default: all out/op_*.json)
"""
# stage35 copy of stage31/oneloop/analysis_ops.py, parametrized by the gauge key GKEY (G0 or GS)
import os, sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / "stage31" / "oneloop"))
GKEY = os.environ.get("GKEY", "G0")
import glob, json, re, sys
from pathlib import Path
import sympy as sp

import ol_engine as E
E.OUT = _P(__file__).resolve().parent / 'out' / ('ct_' + GKEY)
E.OUT.mkdir(parents=True, exist_ok=True)
import ol_engine as _E
_E.OUT = _P(__file__).resolve().parent / 'out' / ('ct_' + GKEY)
_E.OUT.mkdir(parents=True, exist_ok=True)
from ol_engine import Exact, OUT, dump
from ct_step13_operator import OpModes

QP, MC = E.QP, E.MC
ROOT = E.ROOT
PAT = re.compile(r"(.+)\((-?\w+)\)")
LOCALS = {"I": sp.I, "sqrt": sp.sqrt, "log3_2": sp.Symbol("log3_2"), "log2": sp.Symbol("log2")}
for s in E.BASE:
    LOCALS[str(s)] = s


def gen_of(md, label, modemap=None):
    if label == "eta":
        return md.eta
    m = PAT.fullmatch(label)
    name, mode = m.group(1), m.group(2)
    if modemap:
        mode = modemap[mode]
    return md.idx[mode] * E.NP + E.NAMES.index(name)


def parse_poly(md, entries, modemap=None, momsub=None, part="all", zero=None):
    """entries -> engine polynomial; part: 'all' (no logs allowed), 'rat', 'log3_2', 'log2' """
    S = md.S
    out = {}
    for e in entries:
        coef = sp.sympify(e["coefficient"], locals=LOCALS)
        if zero:
            coef = coef.subs(zero)
        if momsub:
            coef = coef.subs(momsub, simultaneous=True)
        coef = sp.expand(coef)
        L3, L2 = LOCALS["log3_2"], LOCALS["log2"]
        if part == "rat":
            coef = sp.expand(coef.subs({L3: 0, L2: 0}))
        elif part in ("log3_2", "log2"):
            coef = sp.expand(coef.coeff(LOCALS[part]))
        else:
            assert not ({L3, L2} & coef.free_symbols), e
        if coef == 0:
            continue
        acc = {(): Exact.const(1)}
        for lab in e["fields"]:
            acc = S.mul(acc, {(gen_of(md, lab, modemap),): Exact.const(1)})
        out = S.add(out, S.scale(Exact.const(coef), acc))
    return out


def bulk(theory):
    src = {"pure": "pure", "gauge": "matter", "matter": "matter"}[theory]
    d = json.load(open(OUT / f"step0_bubbles_{src}.json"))
    zero = {E.YSYM: 0, E.YBSYM: 0} if theory == "gauge" else None
    return d, zero


def placed(md, entries, i, zero=None, part="all"):
    """bulk bilinear kernel (modes p1,-p1, momentum b) placed on the leg p_i of the operator"""
    if i == 1:
        return parse_poly(md, entries, {"p1": "p1", "-p1": "-p1"}, None, part, zero)
    return parse_poly(md, entries, {"p1": "p2", "-p1": "-p2"}, {b: c for b, c in zip(E.BSYM, E.CSYM)}, part, zero)


def contact(md, entries, O, zero=None, part="all"):
    S = md.S
    out = {}
    for i in (1, 2):
        A = placed(md, entries, i, zero, part)
        out = S.add(out, E.cut(md, f"p{i}", A, O))
    return out


def stage24_raw(X, dX, Y, dY):
    p = ROOT / "stage24" / "out" / f"q1_{X}{dX}_{Y}{dY}.json"
    if not p.exists():
        return None
    return json.load(open(p))["gauges"][GKEY]


def analyse(path):
    r = json.load(open(path))
    X, dX, Y, dY = r["pair"]
    theory = r["theory"]
    md = OpModes()
    S = md.S
    O = md.tree_operator(X, dX, Y, dY, "p1", "p2")
    if r["odd_source_eta"]:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    M = E.free_derivation(md, ["p1", "p2"])
    d, zero = bulk(theory)
    A_O = parse_poly(md, r["unmarked_log(L/eps)_A_O"])
    B_O = parse_poly(md, r["unmarked_1/eps_B_O"])
    cut_div = parse_poly(md, r["cut_1/eps"])
    cut_rat = parse_poly(md, r["cut_finite"], part="rat")
    cut_log = parse_poly(md, r["cut_finite"], part="log3_2")
    out = {"pair": r["pair"], "theory": theory}
    chk = {}
    L = S.sub(M(A_O), contact(md, d["G_log(L/eps)_coefficient_A"], O, zero))
    chk["(L) log lock M(A_O) = {A_S,O}"] = not L
    s0p = OUT / f"s0ct_{X}{dX}_{Y}{dY}_{theory}.json"
    if s0p.exists():
        s0 = json.load(open(s0p))
        A_P = parse_poly(md, s0["(s0O)_log(L/eps)_A_P"])
        B_P = parse_poly(md, s0["(s0O)_1/eps_B_P"])
        out["P = s_0 O size"] = s0["P monomials (summed over colours)"]
        out["A_P"] = E.show(md, A_P)
        chk["(L') full log lock M(A_O) - {A_S,O} = A_P  [(s_0O)^CT = A_P log eps]"] = not S.sub(L, A_P)
        out["full_log_lock_residual"] = E.show(md, S.sub(L, A_P))
        B_lock = S.add(S.sub(S.add(S.scale(-1, M(B_O)), contact(md, d["G_1/eps_coefficient_B"], O, zero)), cut_div),
                       B_P)
        chk["(D') full 1/eps lock incl. (s_0O)^CT = -B_P/eps"] = not B_lock
    out["log_lock_residual"] = E.show(md, L)
    out["M(A_O)"] = E.show(md, M(A_O))
    out["{A_S,O}"] = E.show(md, contact(md, d["G_log(L/eps)_coefficient_A"], O, zero))
    D = S.sub(S.add(S.scale(-1, M(B_O)), contact(md, d["G_1/eps_coefficient_B"], O, zero)), cut_div)
    chk["(D) 1/eps lock -M(B_O) + {B_S,O} = div(cut)"] = not D
    out["div_lock_residual"] = E.show(md, D)
    F1 = d.get("F_rat", [])
    K = contact(md, F1, O, zero)
    chk["(K) {F_1, O} = 0"] = not K
    s1_rat = S.sub(cut_rat, K)
    s1_log = cut_log
    chk["(Z) M(s_1 O) = 0 (rational)"] = not M(s1_rat)
    chk["(Z) M(s_1 O) = 0 (log 3/2)"] = not M(s1_log)
    out["M(s_1 O) rational"] = E.show(md, M(s1_rat))
    proj = QP.projector(md)
    cls_rat, cls_log = S.clean(proj(s1_rat)), S.clean(proj(s1_log))
    chk["(C) class free of log(3/2)"] = not cls_log
    out["class"] = E.show(md, cls_rat)
    out["s_1 O raw rational"] = E.show(md, s1_rat)
    out["s_1 O raw log(3/2)"] = E.show(md, s1_log)
    if theory == "matter":
        ref = stage24_raw(X, dX, Y, dY)
        if ref is not None:
            R = S.add(parse_poly(md, ref["raw"]["rational"]), cut_rat)
            Rl = S.add(parse_poly(md, ref["raw"]["log(3/2)"]), cut_log)
            chk["(C) triangles + bubbles = -(Stage 24 raw) (rational)"] = not R
            chk["(C) ... (log 3/2)"] = not Rl
            out["difference_to_stage24_rational"] = E.show(md, R)
    out["checks"] = chk
    out["A_O terms"], out["B_O terms"], out["cut 1/eps terms"] = len(A_O), len(B_O), len(cut_div)
    out["2to1"] = {k: r[k] for k in ("2to1_unmarked_log", "2to1_unmarked_1/eps", "2to1_cut_finite", "2to1_cut_1/eps")}
    return out


if __name__ == "__main__":
    files = sys.argv[1:] or sorted(glob.glob(str(OUT / "op_*.json")))
    allres = []
    for f in files:
        res = analyse(f)
        allres.append(res)
        print(Path(f).name, json.dumps(res["checks"]), flush=True)
    if not sys.argv[1:]:
        dump(OUT / "analysis_ops.json", allres)
