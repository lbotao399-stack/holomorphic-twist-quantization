#!/usr/bin/env python3
"""Stage 31, Step 4: how the one-loop freedoms move s_1, on explicit engine polynomials (standard gauge G_0).

(a) Operator redefinition zeta_1 (finite operator counterterm): s_1' = s_1 + [s_0, zeta_1].  Example: the BRST
    representative shift of the Konishi operator O = tr(phibar Psi) at W = Wbar = 0, zeta_1(O) = kappa tr(V_{+a} lambdabar^a):
    s_0 O = 0, so s_1' O = s_1 O + M zeta_1(O) on the two-leg output.  kappa is fixed so that the raw term
    tr((D_+ c) lambdabar) cancels; what remains is the Noether form  2 alpha tr(lambdabar lambdabar).
(b) Finite action counterterm z: s_1' = s_1 + {z, -}.
    (b1) the QME-restoring counterterm z = -F_1 (Step 0): {F_1, X} = 0 on every letter (F_1 contains only V, phi,
         phibar; the letters contain only c, lambda_-^dd, V, phibar, psi_+, Fbar^dd) - computed in analysis_ops (K);
    (b2) a coupling shift ybar -> ybar + hbar z: {z d_ybar S, O} = z d_ybar(s_0 O) (the tree-level Konishi-anomaly
         term for O_Kon; its size is in out/s0ct_g_be_matter.json);
    (b3) a field redefinition z = {S, G}: {{S,G}, O} = s_0{G,O} - {G, s_0 O} (Jacobi), i.e. [s_0, {G,-}].
Only (a) needs a computation; it is done here.
"""
import json, sys
import sympy as sp

import ol_engine as E
from ol_engine import Exact, OUT, dump
from step13_operator import OpModes
from analysis_ops import parse_poly

MC, QP = E.MC, E.QP


def konishi_shift():
    md = OpModes()
    S = md.S
    from analysis_ops import analyse
    r = analyse(OUT / "op_g_be_gauge.json")
    s1 = parse_poly(md, r["s_1 O raw rational"])
    eta = {(md.eta,): Exact.const(1)}
    # tr(V_{+a} lambdabar^a) with both attachments on (p1, p2), eta on the left (Stage 23 manuscript_konishi form)
    prim, lam_form, raw_form = {}, {}, {}
    for first, second in (("p1", "p2"), ("p2", "p1")):
        for da in range(2):
            for db in range(2):
                coef = MC.EPS[da, db]
                if coef == 0:
                    continue
                vplus = {}
                for mu in range(4):
                    if MC.SIG[mu][0, da] != 0:
                        vplus[(md.idx[first] * E.NP + mu,)] = Exact.const(MC.SIG[mu][0, da])
                lsec = {(md.idx[second] * E.NP + 6 + db,): Exact.const(1)}
                lfirst = {(md.idx[first] * E.NP + 6 + da,): Exact.const(1)}
                cf = {(md.idx[first] * E.NP + 9,): Exact.const(1)}
                deriv = sum((Exact.const(sp.I * MC.SIG[mu][0, da]) * Exact.const(md.mom[first][mu]) for mu in range(4)), Exact())
                prim = S.add(prim, S.scale(Exact.const(coef), S.mul(eta, S.mul(vplus, lsec))))
                lam_form = S.add(lam_form, S.scale(Exact.const(coef), S.mul(eta, S.mul(lfirst, lsec))))
                raw_form = S.add(raw_form, S.scale(Exact.const(coef) * deriv, S.mul(eta, S.mul(cf, lsec))))
    M = E.free_derivation(md, ["p1", "p2"])
    Mp = M(prim)
    # find alpha with s1 = alpha * raw_form (eta-polynomials), then kappa = -alpha
    mono = next(iter(s1))
    alpha = sp.nsimplify(sp.cancel(s1[mono].sym() / raw_form[mono].sym()))
    ok_raw = not S.sub(s1, S.scale(Exact.const(alpha), raw_form))
    ok_prim = not S.sub(Mp, S.sub(S.scale(-1, raw_form), S.scale(-2, lam_form))) or not S.add(Mp, S.sub(raw_form, S.scale(2, lam_form)))
    # M acting on eta-polynomials picks the sign of passing eta; determine sigma with M(prim) = sigma(raw - 2 lam)
    sigma = 1 if not S.sub(Mp, S.sub(raw_form, S.scale(2, lam_form))) else (-1 if not S.add(Mp, S.sub(raw_form, S.scale(2, lam_form))) else 0)
    kappa = -alpha / sigma if sigma else None
    s1p = S.add(s1, S.scale(Exact.const(kappa), Mp)) if sigma else None
    res = {"s_1(eta O_Kon) = alpha * eta tr((D_+ c) lambdabar)": {"alpha": str(alpha), "exact": ok_raw},
           "M(eta tr(V_+ lambdabar)) = sigma * eta [tr((D_+c) lambdabar) - 2 tr(lambdabar lambdabar)]": {"sigma": sigma},
           "zeta_1(O_Kon) = kappa tr(V_+ lambdabar)": {"kappa": str(kappa)},
           "s_1' (eta O_Kon) after the shift": E.show(md, s1p) if s1p is not None else None,
           "s_1' = 2 alpha eta tr(lambdabar lambdabar) exactly": (not S.sub(s1p, S.scale(Exact.const(2 * alpha), lam_form))) if s1p is not None else None}
    return res


if __name__ == "__main__":
    out = {"konishi_brst_shift": konishi_shift()}
    dump(OUT / "step4_examples.json", out)
    print(json.dumps(out, indent=1)[:4000])
