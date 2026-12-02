#!/usr/bin/env python3
"""Stage 34 / complex_rep: the tree-level dictionary between the engine and the article for the restricted theory.

For every letter X in {c, phibar (g), Psi = psihat_+ (be), f (b)} and every allowed colour, compute the engine's
order-g and order-ybar classical variation s^(1) X = {S_3, X} (article bracket = engine physical_heat), outputs at
p1 = b and p2 = c, project both legs to the free cohomology (pi), restrict to holomorphic momenta, and compare with
the article's eq:bv-completed-q-action,
   s_0 c^A        = -(g/2) C^A_BC c^B c^C,
   s_0 phibar_I   = -i g c^A phibar_J (t_A)^J_I,
   s_0 psihat^I   = +i g c^A (t_A)^I_J psihat^J - i sqrt2 (1/2) Wbar^{IJK} phibar_J phibar_K,
   s_0 fhat^A     = -g C^A_BC c^B fhat^C + 2 sqrt2 g kappa^{AB} phibar_J (t_B)^J_I psihat^I,
through the dictionary of art.py.  The two unknown normalizations are solved and then checked on every colour:
   GAMMA:  fhat^A = GAMMA b^A,
   w:      Wbar^{IJK} = w (tr(E^I E^J E^K) + tr(E^I E^K E^J)),  E^I = kappa^{IJ} e_J.
Writes out/tree_dict_NG{NG}_NT{NT}.json
"""
import itertools, json, sys, time
import sympy as sp

import cr_engine as CE
import art as AR

E, MC, QP, Exact = CE.E, CE.MC, CE.QP, CE.Exact
NP, NAMES = CE.NP, CE.NAMES
sys.path.insert(0, str(CE.ROOT / "stage24"))
from q1_analyze import SUB  # noqa: E402

g, yb = E.GSYM, E.YBSYM
GAM, WN = sp.symbols("GAMMA w")
REPNORM = {"c": 1, "lambda_-^ddagger": 1, "bar_phi": 1, "psi_+": sp.Rational(1, 3)}
REP2LET = {"c": "c", "lambda_-^ddagger": "b", "bar_phi": "g", "psi_+": "be"}


def engine_s0(md, X, cX, T):
    """{(letter1, col1, letter2, col2): sympy coefficient (holomorphic momenta)} of s^(1) X_eng(colour cX)"""
    S = md.S
    md.set_colour("x", cX)
    Xp = CE.letter(md, X, "x")
    proj = QP.projector(md)
    out = {}
    for cp1, cp2 in itertools.product(CE.colours(), repeat=2):
        if not CE.trace_nonzero([CE.rev(cX), cp1, cp2]):
            continue
        md.set_colour("p1", cp1)
        md.set_colour("p2", cp2)
        I = CE.vertex(md, ["-x", "p1", "p2"])
        if not I:
            continue
        r = S.clean(proj(S.clean(E.cut(md, "x", I, Xp))))
        for mono, c in r.items():
            names = [NAMES[gg % NP] for gg in mono]
            modes = [md.modes[gg // NP] for gg in mono]
            assert modes == ["p1", "p2"], (modes, names)
            coef = sp.expand(c.sym().subs(SUB, simultaneous=True))
            if coef == 0:
                continue
            key = (REP2LET[names[0]], cp1, REP2LET[names[1]], cp2)
            out[key] = sp.expand(out.get(key, 0) + coef * REPNORM[names[0]] * REPNORM[names[1]])
    return {k: v for k, v in out.items() if v != 0}


# ---------------------------------------------------------------------------------------- article side
def art_letter_in_engine(name, idx, T):
    """article letter (name, index) -> list of (engine letter, colour, factor)"""
    if name == "c":
        return [("c", idx, -1)]
    if name == "phibar":             # lower index I: phibar_I = kappa_IJ phibar^J_eng
        J, k = T.lower(idx)
        return [("g", J, k)]
    if name == "psihat":
        return [("be", idx, 1)]
    if name == "fhat":                # upper index
        return [("b", idx, GAM)]
    if name == "fhat_low":            # fhat_A = kappa_AB fhat^B
        B, k = T.lower(idx)
        return [("b", B, k * GAM)]
    raise KeyError(name)


def engine_letter_in_art(X, cX, T):
    """engine letter X_eng^{cX} -> list of (article letter, index, factor)"""
    if X == "c":
        return [("c", cX, -1)]
    if X == "g":                      # phibar^K_eng = kappa^{KI} phibar_I
        I, k = T.lower(cX)
        return [("phibar", I, k)]
    if X == "be":
        return [("psihat", cX, 1)]
    if X == "b":
        return [("fhat", cX, 1 / GAM)]
    raise KeyError(X)


def Wbar(T, Iu, J, K):
    """w (tr(E^I E^J E^K) + tr(E^I E^K E^J)), E^I = kappa^{IJ} e_J = -E_{rev I}"""
    EI, EJ, EK = [{CE.rev(a): -1} for a in (Iu, J, K)]
    v = T.tr(T.mul(T.mul(EI, EJ), EK)) + T.tr(T.mul(T.mul(EI, EK), EJ))
    return WN * v


def art_s0(name, idx, T):
    """article s_0 of a letter: list of (coef, (name1, idx1), (name2, idx2)) meaning coef * L1(x) L2(x)"""
    GA, MI = T.GA, T.MI
    out = []
    if name == "c":
        for B, Cc in itertools.product(GA, GA):
            v = T.C(idx, B, Cc)
            if v:
                out.append((-g / 2 * v, ("c", B), ("c", Cc)))
    elif name == "phibar":
        for A, J in itertools.product(GA, MI):
            v = T.t(A, J, idx)
            if v:
                out.append((-sp.I * g * v, ("c", A), ("phibar", J)))
    elif name == "psihat":
        for A, J in itertools.product(GA, MI):
            v = T.t(A, idx, J)
            if v:
                out.append((sp.I * g * v, ("c", A), ("psihat", J)))
        for J, K in itertools.product(MI, MI):
            v = Wbar(T, idx, J, K)
            if v != 0:
                out.append((-sp.I * sp.sqrt(2) / 2 * v * yb, ("phibar", J), ("phibar", K)))
    elif name == "fhat":
        for B, Cc in itertools.product(GA, GA):
            v = T.C(idx, B, Cc)
            if v:
                out.append((-g * v, ("c", B), ("fhat", Cc)))
        for B in GA:
            kb = T.kapinv(idx, B)
            if not kb:
                continue
            for J, Iu in itertools.product(MI, MI):
                v = T.t(B, J, Iu)
                if v:
                    out.append((2 * sp.sqrt(2) * g * kb * v, ("phibar", J), ("psihat", Iu)))
    return out


PARITY = {"c": 1, "b": 0, "g": 0, "be": 1}


def to_engine_keys(terms, T):
    """article product terms -> {(L1, c1, L2, c2): coef} in engine letters, both assignments of the two outputs to
    (p1, p2) with the Grassmann sign of the swap"""
    out = {}
    for coef, (n1, i1), (n2, i2) in terms:
        for (L1, c1, f1), (L2, c2, f2) in itertools.product(art_letter_in_engine(n1, i1, T), art_letter_in_engine(n2, i2, T)):
            k = coef * f1 * f2
            key = (L1, c1, L2, c2)
            out[key] = out.get(key, 0) + k
            sgn = -1 if (PARITY[L1] and PARITY[L2]) else 1
            key2 = (L2, c2, L1, c1)
            out[key2] = out.get(key2, 0) + sgn * k
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def run(NG, NT):
    t0 = time.time()
    CE.configure(NG, NT)
    T = AR.Tensors(NG, NT)
    md = CE.BlockGenModes({"x": (0, 1, 1), "p1": (0, 1, 0), "p2": (0, 0, 1)})
    res = {"NG": NG, "NT": NT, "tensor checks": {k: str(v) for k, v in AR.check_tensors(T).items()}}
    eqs = []
    rows = {}
    for X in ("c", "g", "be", "b"):
        cols = CE.gauge_colours() if X in ("c", "b") else CE.matter_colours()
        for cX in cols:
            eng = engine_s0(md, X, cX, T)
            pred = {}
            for an, ai, f in engine_letter_in_art(X, cX, T):
                for k, v in to_engine_keys(art_s0(an, ai, T), T).items():
                    pred[k] = sp.expand(pred.get(k, 0) + f * v)
            keys = set(eng) | set(pred)
            diffs = {k: sp.expand(eng.get(k, 0) - pred.get(k, 0)) for k in keys}
            diffs = {k: v for k, v in diffs.items() if v != 0}
            rows[f"{X}{cX}"] = {"engine terms": len(eng), "predicted terms": len(pred),
                                "engine": {str(k): str(v) for k, v in eng.items()},
                                "difference (engine - article)": {str(k): str(v) for k, v in diffs.items()}}
            eqs += list(diffs.values())
        print(X, "done", round(time.time() - t0, 1), flush=True)
    # solve for GAMMA, w: each difference must vanish; collect coefficient equations in g, ybar
    eqs2 = []
    for e in eqs:
        num = sp.numer(sp.together(e))
        for c in sp.Poly(num, g, yb).coeffs():
            eqs2.append(sp.expand(c))
    sol = sp.solve(list(set(eqs2)), [GAM, WN], dict=True) if eqs2 else [{}]
    res["solution GAMMA, w"] = [{str(k): str(v) for k, v in s.items()} for s in sol]
    ok = False
    if sol:
        s = sol[0]
        ok = all(sp.simplify(e.subs(s)) == 0 for e in eqs)
    res["all letters, all colours agree with eq:bv-completed-q-action after solving"] = ok
    res["rows"] = rows
    res["seconds"] = round(time.time() - t0, 1)
    CE.dump(CE.OUT / f"tree_dict_NG{NG}_NT{NT}.json", res)
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1, default=str))
    return res


if __name__ == "__main__":
    NG, NT = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 3)
    run(NG, NT)
