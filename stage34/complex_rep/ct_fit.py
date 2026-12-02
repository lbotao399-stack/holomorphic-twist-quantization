#!/usr/bin/env python3
"""Stage 34 / complex_rep, gap 4: read the operator logarithms of ct_analysis.py on the classes of the letters.

For each family of gauge-invariant two-letter operators, project (pi x pi, holomorphic momenta) the three pieces
   A_O         the 1PI-in-O log (vertex part),
   {G_S, O}    the field-redefinition part (G_S the primitive of the bulk log counterterm on the bilinear, M G_S = A_S),
   Ahat_O      = A_O - {G_S, O}, the log left after the field redefinition,
and solve  class(piece of O_X) = sum_Y M_XY class(tree O_Y)  exactly over the family (residual reported).
Single letters: the field-redefinition log of phibar and psihat (one leg), gamma_letter = class coefficient of
-{G_S, X}.  Units 1/(16 pi^2) per log(L) (O[L] = O + hbar * coefficient * log L).
Writes out/ct_fit_NG{NG}NT{NT}.json
"""
import itertools, json, re, sys
import sympy as sp

import cr_engine as CE
import ct_analysis as CA

E, MC, QP, Exact = CE.E, CE.MC, CE.QP, CE.Exact
sys.path.insert(0, str(CE.ROOT / "stage24"))
from q1_analyze import SUB  # noqa: E402

g, y, yb = E.GSYM, E.YSYM, E.YBSYM
FAMILIES = {
    "Konishi family": ["K_Q = phibar_{Q_i} psihat^{Q_i}", "K_Qt = phibar_{Qt_i} psihat^{Qt_i}", "K_S = phibar_S psihat^S",
                       "Konishi K = phibar_I psihat^I", "B = K_Q - K_Qt (u(1)_B current)"],
    "phibar phibar family": ["Mbar = phibar_{Q_i} phibar_{Qt_i}", "phibar_S^2"],
    "psihat psihat": ["psihat^{Q_i} psihat^{Qt_i}"],
}


def class_vec(md, proj, by_col):
    """{cp1|cp2: entries} -> {(field1, cp1, field2, cp2, extra): coefficient} after pi x pi and holomorphic momenta"""
    S = md.S
    out = {}
    for oc, ent in by_col.items():
        poly = CA.parse(md, ent)
        cl = S.clean(proj(poly))
        for mono, c in cl.items():
            v = sp.expand(c.sym().subs(SUB, simultaneous=True))
            if v == 0:
                continue
            key = (oc,) + tuple(md.describe(mono))
            out[key] = sp.expand(out.get(key, 0) + v)
    return {k: v for k, v in out.items() if v != 0}


def solve_family(target, basis):
    """target = sum_j a_j basis_j + residual, exact; returns (a, residual)"""
    keys = sorted(set(target) | {k for b in basis for k in b}, key=str)
    a = sp.symbols(f"a0:{len(basis)}")
    eqs = [sp.expand(target.get(k, 0) - sum(a[j] * basis[j].get(k, 0) for j in range(len(basis)))) for k in keys]
    sol = sp.solve([e for e in eqs if e != 0], a, dict=True)
    if not sol:
        # least-squares-free fallback: solve on the keys present in the basis, report the residual
        bkeys = [k for k in keys if any(b.get(k, 0) != 0 for b in basis)]
        eqs_b = [sp.expand(target.get(k, 0) - sum(a[j] * basis[j].get(k, 0) for j in range(len(basis)))) for k in bkeys]
        sol = sp.solve([e for e in eqs_b if e != 0], a, dict=True) or [{}]
    s = sol[0]
    coeffs = [sp.simplify(s.get(a[j], 0)) for j in range(len(basis))]
    res = {k: sp.expand(target.get(k, 0) - sum(coeffs[j] * basis[j].get(k, 0) for j in range(len(basis)))) for k in keys}
    return coeffs, {str(k): str(v) for k, v in res.items() if v != 0}


def letter_field_log(md, proj, D, X, col):
    """-{G_S, X} on one leg p1, class coefficient on X (the field-redefinition log of a single letter)"""
    S = md.S
    md.colour.update({"p1": col, "-p1": CE.rev(col)})
    Xp = CE.letter(md, X, "p1")
    odd = CE.LETTER_PARITY[X] == 1
    if odd:
        Xp = S.mul({(md.eta,): Exact.const(1)}, Xp)
    GS = CA.parse(md, D.bulkdata(col).get("G_A (M G_A = A)", []))
    AS = CA.parse(md, D.bulkdata(col)["G_log(L/eps)_coefficient_A"])
    cg = S.clean(E.cut(md, "p1", GS, Xp))
    ca = S.clean(E.cut(md, "p1", AS, Xp))
    M = E.free_derivation(md, ["p1"])
    sg = -1 if not S.clean(S.add(M(cg), ca)) else (1 if not S.clean(S.sub(M(cg), ca)) else 0)
    clX = S.clean(proj(Xp))
    clG = S.clean(proj(S.scale(-sg if sg else -1, cg)))
    # coefficient r with class(-sg{G,X}) = r class(X)
    r = None
    for mono, c in clX.items():
        if mono in clG:
            r = sp.simplify(sp.expand(clG[mono].sym()) / sp.expand(c.sym()))
            break
    rest = S.clean(S.sub(clG, S.scale(Exact.const(r), clX))) if r is not None else clG
    F1 = S.add(CA.parse(md, D.bulkdata(col).get("F_rat", [])), CA.parse(md, D.bulkdata(col).get("F_log2", [])))
    cf = S.clean(E.cut(md, "p1", F1, Xp))
    return {"{F_1, X} (finite QME counterterm on the letter; expected 0)": CE.show(md, cf),
            "sign (M{G,X} = sign{A_S,X})": sg, "log coefficient of X": str(r),
            "residual (other classes)": CE.show(md, rest), "-{G_S,X} raw": CE.show(md, S.scale(-1, cg))}


def run(NG, NT):
    CE.configure(NG, NT)
    md = CE.BlockPairModes()
    proj = QP.projector(md)
    D = CA.Data(NG, NT)
    ca = json.load(open(CE.OUT / f"ct_analysis_NG{NG}NT{NT}.json"))
    ops = ca["operators"]
    out = {"units": "1/(16 pi^2) per log L; C111 engine variables (g-even entries are C135-invariant)", "families": {},
           "single letters": {}}
    a = NG
    for X, cols in (("g", [(a, 0), (0, a), (a, a)]), ("be", [(0, a), (a, 0), (a, a)])):
        for col in cols:
            out["single letters"][f"{X}{col}"] = letter_field_log(md, proj, D, X, col)
    for fam, names in FAMILIES.items():
        names = [n for n in names if n in ops]
        basis_names = names[:3] if fam == "Konishi family" else names
        trees = [class_vec(md, proj, ops[n]["O tree by output colours"]) for n in basis_names]
        res = {}
        for n in names:
            r = {}
            for piece, key in (("A_O (vertex)", "A_O by output colours"),
                               ("{G_S,O} (field redefinition)", "{G_S,O} by output colours"),
                               ("Ahat_O = A_O - {G_S,O}", "Ahat_O = A_O - {G_S,O} by output colours"),
                               ("Ahat'_O (eom-reduced)", "Ahat' by output colours")):
                tv = class_vec(md, proj, ops[n].get(key, {}))
                coeffs, resid = solve_family(tv, trees)
                r[piece] = {"coefficients on " + ", ".join(basis_names): [str(c) for c in coeffs], "residual": resid}
            r["checks"] = {k: v for k, v in ops[n].items() if k.startswith("lock") or k.startswith("M Ahat") or k.startswith("2->1 logs are")}
            r["2->1 log"] = ops[n].get("2->1 log by output colour", {})
            M0 = E.free_derivation(md, ["-p0"])
            P0 = E.pi_automorphism(md, ["-p0"])
            chk = {}
            for oc, ent in r["2->1 log"].items():
                poly = CA.parse(md, ent)
                chk[oc] = {"M (2->1 log) = 0": not md.S.clean(M0(poly)),
                           "Pi (2->1 log) = 0 (no class: M-exact if closed)": not md.S.clean(P0(poly))}
            r["2->1 log checks"] = chk
            r["A_P"] = ops[n].get("A_P by output colours", {})
            r["locks"] = {k: v for k, v in ops[n].items() if k.startswith("lock")}
            res[n] = r
        out["families"][fam] = res
        print(fam, json.dumps({n: {p: (v["coefficients on " + ", ".join(basis_names)], len(v["residual"])) for p, v in r.items() if isinstance(v, dict) and "residual" in v}
                               for n, r in res.items()}, indent=0), flush=True)
    CE.dump(CE.OUT / f"ct_fit_NG{NG}NT{NT}.json", out)
    print(json.dumps(out["single letters"], indent=0)[:3000])


if __name__ == "__main__":
    NG, NT = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 3)
    run(NG, NT)
