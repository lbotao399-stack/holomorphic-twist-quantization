#!/usr/bin/env python3
"""Named form of the sigma-transport U_sigma(O) and of the sigma-dependent log mixing, for the pairs where they are
nonzero.  U_sigma is the local primitive of delta s_1 (holo_exact), symmetrized under the exchange of the two output
legs (still a primitive, checked), and fitted to a basis of two-field operators (opbasis.py), separately for the
rational, log(3/2) and log(4/3) parts.  Engine normalization (traced gl(2) operators, units g^2/16pi^2)."""
import json, sys
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, Exact, OUT
from op_sigma import OpModes, MODES
from analysis_sigma import parse, contact, PARTS
import holo_exact as HX
import opbasis as OB

md = OpModes(MODES)
DL = []
S = md.S
ETA = {(md.eta,): Exact.const(1)}


def op(X, dX, Y, dY):
    O = md.operator(X, dX, Y, dY, "p1", "p2")
    return S.mul(ETA, O) if S.parity(O) == 1 else O


def spinor(kind):
    """adot -> list of (field, coef(mode)) for the holomorphic spinor objects"""
    if kind == "V":
        return lambda a, m: OB.Vplus(a)
    if kind == "lb":
        return lambda a, m: [("bar_lambda_dot+" if a == 0 else "bar_lambda_dot-", 1)]
    if kind.startswith("d:"):
        f = kind[2:]
        return lambda a, m: [(n, c * OB.dplus(md, m, a)) for n, c in COMPONENTS.get(f, [(f, 1)])]
    raise ValueError(kind)


# the letter psihat_+ = psi_+ + i sqrt2 Fbar^ddagger (components as in md.operator("be"))
COMPONENTS = {"psihat": [("psi_+", 1), ("bar_F^ddagger", sp.I * sp.sqrt(2))]}


def dressed(A, d):
    """the spinor object A with one extra holomorphic derivative d_{+d} on its field"""
    return lambda a, m: [(n, c * OB.dplus(md, m, d)) for n, c in A(a, m)]


def divV_times(field, eta, d=None, on_v=False):
    out = {}
    for m1, m2 in (("p1", "p2"), ("p2", "p1")):
        extra = 1 if d is None else OB.dplus(md, m1 if on_v else m2, d)
        for ad, sgn, ad2 in ((0, 1, 1), (1, -1, 0)):
            for n, cf in OB.Vplus(ad):
                for f, cc in COMPONENTS.get(field, [(field, 1)]):
                    p = OB.mono(md, [(n, m1), (f, m2)], extra * cc * sgn * cf * OB.dplus(md, m1, ad2))
                    out = S.add(out, S.mul(ETA, p) if eta else p)
    return S.clean(out)


def basis_for(odd, fields, dlist=()):
    """a basis built from the fields that occur; dlist: holomorphic derivative indices carried by the letters, each
    added once on either leg of every bilinear (names with D{d}_ on the dressed leg)"""
    B = []
    other = [f for f in ("c", "bar_phi", "psi_+", "lambda_-^ddagger") if f in fields]
    if "bar_F^ddagger" in fields:
        other = [f for f in other if f != "psi_+"] + ["psihat"]
    pairs = []                                   # (name, A, B) with A, B spinor objects
    for f in other:
        pairs.append((f"tr(V_+adot d_+^adot {f})", spinor("V"), spinor("d:" + f)))
    if any(f.startswith("bar_lambda") for f in fields):
        pairs.append(("tr(V_+adot lbar^adot)", spinor("V"), spinor("lb")))
        for f in other:
            pairs.append((f"tr(lbar_adot d_+^adot {f})", spinor("lb"), spinor("d:" + f)))
    if {"V0", "V1", "V2", "V3"} & set(fields):
        pairs.append(("tr(V_+adot V_+^adot)", spinor("V"), spinor("V")))
    for n, A, Bs in pairs:
        B.append((n, OB.sym2(md, A, Bs, eta=odd)))
        for d in dlist:
            B.append((f"{n} [D{d+1} on 1st]", OB.sym2(md, dressed(A, d), Bs, eta=odd)))
            B.append((f"{n} [D{d+1} on 2nd]", OB.sym2(md, A, dressed(Bs, d), eta=odd)))
    for f in other:
        B.append((f"tr((d_+^adot V_+adot) {f})", divV_times(f, odd)))
        for d in dlist:
            B.append((f"tr((d_+^adot V_+adot) D{d+1} {f})", divV_times(f, odd, d)))
            B.append((f"tr(D{d+1}(d_+^adot V_+adot) {f})", divV_times(f, odd, d, on_v=True)))
    uniq = []
    for n, b in B:
        b = S.clean(b)
        if b and all(S.clean(S.sub(b, b2)) and S.clean(S.add(b, b2)) for _, b2 in uniq):
            uniq.append((n, b))
    return uniq


def fields_of(poly):
    out = set()
    for m in poly:
        for g in m:
            if g != md.eta:
                out.add(E.NAMES[g % E.NP])
    return out


def run(X, dX, Y, dY):
    t = f"{X}{dX}_{Y}{dY}"
    global DL
    DL = sorted({int(x) - 1 for x in dX + dY})
    O = op(X, dX, Y, dY)
    odd = S.parity(md.operator(X, dX, Y, dY, "p1", "p2")) == 1
    th = "matter" if (OUT / f"opsig_{t}_matter.json").exists() else "gauge"
    dl = json.load(open(OUT / f"opsig_{t}_{th}.json"))
    bp = json.load(open(OUT / "bulkpost_matter.json"))
    hs = HX.HoloSolver(md, ["p1", "p2"])
    res = {"pair": [X, dX, Y, dY], "U": {}, "logs": {}}
    for part in PARTS:
        v = S.clean(S.sub(parse(md, dl["delta_cut_finite[all]"], part=part),
                          contact(md, bp.get(f"delta_F_{part}", []), O)))
        if not v:
            continue
        if S.clean(hs.M(v)):
            res["U"][part] = "delta s_1 not M-closed"
            continue
        U, cls, ok = hs.primitive(v)
        U = OB.symmetrize(md, U)
        assert not S.clean(S.sub(hs.M(U), v)) and not cls and ok
        vals, resid = OB.fit(md, U, basis_for(odd, fields_of(U), DL))
        res["U"][part] = {"fit": {k: str(x).replace("unused", "sigma") for k, x in (vals or {}).items() if x != 0},
                          "residual": SE.show(md, resid), "raw": SE.show(md, U)}
        print(t, part, res["U"][part]["fit"], "residual", len(resid), flush=True)
    for lab, z in (("W=0", {E.YSYM: 0, E.YBSYM: 0}), ("y", None)):
        A = parse(md, dl["delta_A_O_log[all]"], part="any", zero=z)
        if not A:
            res["logs"][lab] = {}
            continue
        B = [("O", O), ("tr(phibar psihat) [Konishi]", op("g", "", "be", "")),
             ("tr(phibar phibar)", op("g", "", "g", "")), ("tr(c c)", op("c", "", "c", "")),
             ("tr(c fhat)", op("c", "", "b", ""))] + \
            [(f"tr(D{d+1}phibar psihat) [Konishi tower]", op("g", str(d + 1), "be", "")) for d in DL] + \
            [(f"tr(phibar D{d+1}psihat) [Konishi tower]", op("g", "", "be", str(d + 1))) for d in DL] + \
            basis_for(odd, fields_of(A), DL)
        uniq = []
        for n, b in B:
            if b and all(S.clean(S.sub(b, b2)) and S.clean(S.add(b, b2)) for _, b2 in uniq):
                uniq.append((n, b))
        B = uniq
        vals, resid = OB.fit(md, A, B)
        res["logs"][lab] = {"fit": {k: str(x).replace("unused", "sigma") for k, x in (vals or {}).items() if x != 0},
                            "residual": SE.show(md, resid)}
        print(t, lab, "log:", res["logs"][lab]["fit"], "residual", len(resid), flush=True)
    return res


if __name__ == "__main__":
    out = {}
    for t in sys.argv[1:]:
        X, dX, Y, dY = (t.split(":") + ["", "", "", ""])[:4]
        out[t] = run(X, dX, Y, dY)
    SE.dump(OUT / f"transport_fit_{'_'.join(a.replace(':', '') for a in sys.argv[1:])}.json", out)
