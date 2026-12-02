#!/usr/bin/env python3
"""Stage 31, Step 0, bilinear part: the one-loop QME defect O_1^{(2)} and the bulk counterterm S^CT_1^{(2)}
in the standard gauge G_0 (manuscript component action, heat-kernel regulator).

Graphs (external legs at p1 = b with colour E_01 and -p1 with colour E_10; all 16 internal gl(2) colours):
  * cut bubbles:      w sum_{m} d_{P_o} {I1, I2}_{Kcheck_m}        (from (1/2){S,S}_Kcheck, the defect E_eps)
  * unmarked bubble:  w d_{P_1} d_{P_2} (I1 I2)                      (one-loop graphs G of S_eps[L]: -S_1[L] = -S^CT + G)
  * quartic tadpole:  - w d_P S_4                                     (also in G)
with d_P in the article convention (ol_engine.propagate) and w = 1/2: a mode configuration that is invariant
under an affine involution of the loop momentum (q -> p - q for the bubble, q -> -q for the tadpole) contains each
Wick pattern twice.
The QME defect at order hbar is O_1 = lim_{eps->0} [cut graphs + s_0 S^CT_1(eps)], and finiteness requires
     div(cut graphs) + M S^CT_{1/eps} = 0,   M S^CT_{log} = 0,
with S^CT_1(eps) = sing(G) = -A log(eps) + B/eps when G = A log(L/eps) + B/eps + finite.

Checks done here (exact):
  (1) M O_1^{(2)} = 0;                 (2) div lock: div(cut) + M B = 0;      (3) M A = 0;
  (4) reflection symmetry of O_1^{(2)}; (5) class Pi(p1)Pi(-p1) O_1^{(2)} = 0 and F^{(2)} = K O_1^{(2)} with
      M F^{(2)} = O_1^{(2)} (F symmetrized).
Usage: python3 step0_bubbles.py pure|matter
"""
# stage35 copy of stage31/oneloop/step0_bubbles.py, parametrized by the gauge key GKEY (G0 or GS)
import os, sys as _sys
from pathlib import Path as _P
_sys.path.insert(0, str(_P(__file__).resolve().parents[2] / "stage31" / "oneloop"))
GKEY = os.environ.get("GKEY", "G0")
import itertools, json, sys, time
import sympy as sp

import ol_engine as _E
_E.OUT = _P(__file__).resolve().parent / 'out' / ('ct_' + GKEY)
_E.OUT.mkdir(parents=True, exist_ok=True)
from ol_engine import (GenModes, vertex, quartic, propagate, cut, free_derivation, keep_external, Integrator,
                       integrate_poly, to_exact, homotopy_K, pi_automorphism, substitute, show, show_sym, dump,
                       ghost_degree, Exact, OUT, BSYM, SECTORS_ALL)

MODES = {"k1": (1, 0, 0), "k2": (1, -1, 0), "p1": (0, 1, 0)}
EXT = ["p1", "-p1"]
W = Exact.const(sp.Rational(1, 2))


def reflect(md, poly):
    return substitute(md, poly, {"p1": "-p1", "-p1": "p1", "k1": "k1", "-k1": "-k1", "k2": "k2", "-k2": "-k2"},
                      {b: -b for b in BSYM})


def run(which):
    t0 = time.time()
    sectors = {"pure": ("pure_gauge",), "gauge": ("pure_gauge", "gauge_matter")}.get(which, SECTORS_ALL)
    md = GenModes(MODES)
    S = md.S
    md.set_colour("p1", (0, 1))
    num = {"cut1": {}, "cut2": {}, "unmarked": {}, "tadpole": {}}
    for a, b, c, d in itertools.product(range(2), repeat=4):
        md.set_colour("k1", (a, b))
        md.set_colour("k2", (c, d))
        I1 = vertex(md, ["-k1", "k2", "p1"], sectors)
        I2 = vertex(md, ["k1", "-k2", "-p1"], sectors)
        c1 = propagate(md, "k2", GKEY, cut(md, "k1", I1, I2))
        c2 = propagate(md, "k1", GKEY, cut(md, "k2", I1, I2))
        un = propagate(md, "k1", GKEY, propagate(md, "k2", GKEY, S.mul(I1, I2)))
        for key, val in (("cut1", c1), ("cut2", c2), ("unmarked", un)):
            num[key] = S.add(num[key], S.scale(W, keep_external(md, val, EXT)))
        print("colour", (a, b, c, d), {k: len(v) for k, v in num.items()}, round(time.time() - t0, 1), flush=True)
    for a, b in itertools.product(range(2), repeat=2):
        md.set_colour("k1", (a, b))
        Q4 = quartic(md, ["k1", "-k1", "p1", "-p1"], sectors)
        tad = S.scale(-W, propagate(md, "k1", GKEY, Q4))
        num["tadpole"] = S.add(num["tadpole"], keep_external(md, tad, EXT))
    print("tadpole terms", len(num["tadpole"]), flush=True)

    bub = Integrator([[0, 0, 0, 0], list(BSYM)])
    tadI = Integrator([[0, 0, 0, 0]])
    cut_fin = {}
    cut_div = {}
    for key, c in (("cut1", 1), ("cut2", 2)):
        for mono, v in integrate_poly(S, num[key], lambda x: bub.cut_fin(x, c)).items():
            cut_fin[mono] = sp.expand(cut_fin.get(mono, 0) + v)
        for mono, v in integrate_poly(S, num[key], lambda x: bub.cut_div(x, c)).items():
            cut_div[mono] = sp.expand(cut_div.get(mono, 0) + v)
    A = integrate_poly(S, num["unmarked"], bub.un_log)
    B = integrate_poly(S, num["unmarked"], bub.un_div)
    B2 = integrate_poly(S, num["unmarked"], bub.un_div2)
    for mono, v in integrate_poly(S, num["tadpole"], tadI.un_log).items():
        A[mono] = sp.expand(A.get(mono, 0) + v)
    for mono, v in integrate_poly(S, num["tadpole"], tadI.un_div).items():
        B[mono] = sp.expand(B.get(mono, 0) + v)
    for mono, v in integrate_poly(S, num["tadpole"], tadI.un_div2).items():
        B2[mono] = sp.expand(B2.get(mono, 0) + v)
    clean = lambda d: {m: v for m, v in d.items() if v != 0}
    cut_fin, cut_div, A, B, B2 = map(clean, (cut_fin, cut_div, A, B, B2))
    print("integrated", len(cut_fin), len(cut_div), len(A), len(B), len(B2), round(time.time() - t0, 1), flush=True)

    # split the defect into rational and log2 parts
    log2 = sp.Symbol("log2")
    O_rat = {m: sp.expand(v.subs(log2, 0)) for m, v in cut_fin.items()}
    O_log = {m: sp.expand(v.coeff(log2)) for m, v in cut_fin.items()}
    O_rat, O_log = clean(O_rat), clean(O_log)
    assert all(log2 not in v.free_symbols for v in list(A.values()) + list(B.values()) + list(cut_div.values()))
    Ex = lambda d: to_exact(d)
    M = free_derivation(md, EXT)
    res = {"theory": which, "sectors": list(sectors), "gauge": GKEY, "colour": "gl(2): E01 at p1=b, E10 at -p1",
           "units": "1/(16 pi^2); defect = lim [cut graphs + s_0 S^CT]; G = unmarked graphs of -S_1[L] + S^CT",
           "numerator_terms": {k: len(v) for k, v in num.items()}}
    res["defect_finite_rational"] = show_sym(md, O_rat)
    res["defect_finite_log2"] = show_sym(md, O_log)
    res["cut_graphs_1/eps"] = show_sym(md, cut_div)
    res["G_log(L/eps)_coefficient_A"] = show_sym(md, A)
    res["G_1/eps_coefficient_B"] = show_sym(md, B)
    res["G_1/eps^2_coefficient"] = show_sym(md, B2)
    checks = {}
    checks["M O_rat = 0"] = not M(Ex(O_rat))
    checks["M O_log2 = 0"] = not M(Ex(O_log))
    # div lock: div(cut) + M(S^CT_{1/eps}) = 0 with S^CT_{1/eps} = B
    lock = S.add(Ex(cut_div), M(Ex(B)))
    checks["div lock: div(cut) + M B = 0"] = not lock
    res["div_lock_residual"] = show(md, lock)
    lockm = S.sub(Ex(cut_div), M(Ex(B)))
    checks["(control) div(cut) - M B = 0"] = not lockm
    checks["M A = 0 (log counterterm free-invariant)"] = not M(Ex(A))
    res["M_A"] = show(md, M(Ex(A)))
    checks["no 1/eps^2"] = not B2
    for name, d in (("rat", O_rat), ("log2", O_log)):
        P = Ex(d)
        checks[f"reflection symmetric O_{name}"] = not S.sub(reflect(md, P), P)
        cls = pi_automorphism(md, EXT)(P)
        checks[f"class Pi Pi O_{name} = 0"] = not cls
        res[f"class_O_{name}"] = show(md, cls)
        if not cls:
            K = homotopy_K(md, EXT)
            F = K(P)
            Fs = S.scale(Exact.const(sp.Rational(1, 2)), S.add(F, reflect(md, F)))
            checks[f"M F_{name} = O_{name}"] = not S.sub(M(Fs), P)
            res[f"F_{name}"] = show(md, Fs)
            res[f"F_{name}_ghost_degrees"] = sorted({ghost_degree(md, m) for m in Fs})
    res["checks"] = checks
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(checks, indent=1), flush=True)
    dump(OUT / f"step0_bubbles_{which}.json", res)
    return res


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "pure")
