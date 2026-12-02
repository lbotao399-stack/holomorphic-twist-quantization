#!/usr/bin/env python3
"""Ch3-2 (2)+(3): the glueball  kappa^{AB} fhat_A fhat_B  at orders g^2 and g^3, read off shell from out/ff_offshell.json.

Article claim (eq:bmhv-glueball-fullg), at c = 0, Phi^dd = 0, with s_0 lambda^dd_{-B} = -i (nabla_{+a} lambdabar^a)_B:
  s_1(kappa fhat fhat) = (g^2 C_2/16 pi^2) [ 4 T1 + 4/3 T2 - 2/3 T3 + 1/6 T4 ],
  T1 = (nabla_{+a} f)^X lambdabar^{a X},  T2 = f^X E^X,  T3 = V_{+a}^X (nabla_+^a E)^X,  T4 = C^X_{YZ} V_{+a}^Y V_+^{a Z} E^X,
  E = nabla_{+a} lambdabar^a  (lambda_- equation of motion).
In engine language (lib36 dictionary) the engine computes s_1(delta frak f frak f) = -1/4 s_1(kappa fhat fhat), so the
engine total must equal  -1/4 * C2_ENG * [4 T1 + 4/3 T2 - 2/3 T3 + 1/6 T4]  with C2_ENG = -6 (su(3), tr t t = delta).
The fit below leaves the four coefficients free and also records every non-BPS (lambda_a, V_-, p_-) component.
Per-diagram rational weights (Table 3.1 panel b3) are the coefficients of each diagram family on the same basis
plus its residual (a single diagram need not be gauge covariant).  -> out/glue_fit.json"""
import json
import numpy as np
import sympy as sp
import lib36 as L
import ops36 as O

d = json.load(open(L.OUT / "ff_offshell.json"))
C2 = L.C2_ENG()
ext2 = [("L", 0, "C"), ("V", 1, "D")]
ext3 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]


def kappa(cd):
    """contract the operator colours A, B with delta"""
    out = {}
    for (Fs, ds), e in cd.items():
        ck = (Fs, tuple(ds) + (("A", "B"),))
        out[ck] = sp.expand(out.get(ck, 0) + e)
    return out


T1 = O.raise_contract(lambda a: O.nabla(O.fN(), "+", a), lambda b: O.lbN(b))
T2 = O.contract(O.fN(), O.Elam())
T3 = O.raise_contract(lambda a: O.Vp(a), lambda b: O.nabla(O.Elam(), "+", b))


def T4(_lab=None):
    out = []
    for (a, b), e in O.EPS.items():
        out += [(e * k, c, fs) for (k, c, fs) in O.contract(O.bracket(O.Vp(a), O.Vp(b)), O.Elam())()]
    return out


BASIS = [("4T1 (class)", T1), ("T2 = f.E", T2), ("T3 = V.nabla E", T3), ("T4 = [V,V].E", T4)]
PRED = np.array([4, 4 / 3, -2 / 3, 1 / 6]) * (-0.25 * C2)


def family(lab):
    seq, terms, ext = lab.split(" :: ")
    vs = seq.split("|") if seq else []
    X = terms.split(",")[0]
    nl = ("Ef_nl" in X) + ("f_nl" in X.replace("Ef_nl", ""))
    if "4g" in vs:
        return "triangle with quartic vertex"
    if len(vs) == 3:
        return "box (3 cubic vertices)"
    if len(vs) == 2:
        if "f_nl" in X.replace("Ef_nl", ""):
            return "curvature triangle (f_nl leg)"
        if "Ef_nl" in X:
            return "hat-gluon triangle (E_f nonlinear)"
        return "triangle (2 cubic vertices)"
    if len(vs) == 1:
        return "bubble (1 vertex)"
    return "other"


def channel_total(ch, ext, by_family=False):
    tot, fams = {}, {}
    for lab, ent in d[ch].items():
        cd = kappa(L.to_cdict(ent))
        tot = L.add_cdict(tot, cd)
        f = family(lab)
        fams[f] = L.add_cdict(fams.get(f, {}), cd)
    return tot, fams


def mes(ext):
    return [(n, O.me(op, ext)) for n, op in BASIS]


def analyse(ch, ext, free, nb):
    tot, fams = channel_total(ch, ext)
    syms = L.syms_for(ext)
    basis = mes(ext)
    res = {}
    # non-BPS content of the total
    nbps = {ck: L.nonbps_part(e, ext) for ck, e in tot.items()}
    nbps = {ck: e for ck, e in nbps.items() if e != 0}
    r0, mx0, nr0, ny0 = L.fit(nbps, [], free, syms) if nbps else (None, 0.0, 0.0, 0.0)
    res["nonBPS_norm_total"] = ny0
    r, mx, nr, ny = L.fit(tot, [b for _, b in basis[:nb]], free, syms)
    res["total_fit"] = {n: str(L.qround(x)) for (n, _), x in zip(basis[:nb], r)}
    res["total_fit_over_prediction"] = [str(L.qround(x / p)) for x, p in zip(r, PRED[:nb])]
    res["total_residual_max"] = mx
    res["total_norm"] = ny
    fam = {}
    for f, cd in sorted(fams.items()):
        rr, mxf, nrf, nyf = L.fit(cd, [b for _, b in basis[:nb]], free, syms)
        nb_f = {ck: L.nonbps_part(e, ext) for ck, e in cd.items()}
        nb_f = {ck: e for ck, e in nb_f.items() if e != 0}
        nbn = L.fit(nb_f, [], free, syms)[3] if nb_f else 0.0
        fam[f] = dict(coeffs={n: str(L.qround(x)) for (n, _), x in zip(basis[:nb], rr)},
                      coeffs_in_units_of_class=[str(L.qround(x / (PRED[0]))) for x in rr],
                      residual_norm=nrf, norm=nyf, nonBPS_norm=nbn)
    res["families"] = fam
    return res


if __name__ == "__main__":
    out = {"C2_ENG": C2, "prediction_engine_units": list(PRED)}
    out["g2"] = analyse("g2_LV", ext2, ["C", "D"], 3)
    print(json.dumps(out["g2"], indent=1))
    # at three fields T1 + 2T2 - T3 + T4/2 = 0 (chk_fierz.py): expand on the independent triple, then fix the T4
    # coefficient beta of B_glue with the order-g^2 coefficients (6, 2, -1) held fixed (chk_rank.py)
    out["g3"] = analyse("g3_LVV", ext3, ["C", "D", "E"], 3)
    out["g3"]["note"] = "basis T1,T2,T3 at three fields; with (6,2,-1) fixed the T4 coefficient is 3/4 engine = 1/2 article"
    print(json.dumps(out["g3"], indent=1))
    json.dump(out, open(L.OUT / "glue_fit.json", "w"), indent=1)
