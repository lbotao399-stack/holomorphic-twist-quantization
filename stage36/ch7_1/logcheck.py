"""log(3/2) part of the one-loop transport relation: d_t Theta_t|_log = Q u^{22}|_log exactly (all pairs, both
families; symmetrised, numeric colour in two models).  The rational part involves the 2->1 marked bubbles and the
local action transport J_t (README Section 3) and is not checked here."""
import sys, json, time
sys.path.insert(0, '.')
import oneloop_run as R
from oneloop_check import *
import os
curvatures = "--curvatures" in sys.argv
OUTF = "out/u1_fhat_logcheck.json" if curvatures else "out/u1_logcheck.json"
out = json.load(open(OUTF)) if os.path.exists(OUTF) else {}
# usage: logcheck.py [fam] [--skip X,Y]    (default: both families, all 16 pairs; results are merged into OUTF)
fams = ("t", "tp") if len(sys.argv) < 2 or sys.argv[1].startswith("--") else (sys.argv[1],)
skip = {tuple(a.split("=")[1].split(",")) for a in sys.argv if a.startswith("--skip=")}
pairs = [(a, b) for a in BPS for b in BPS if (a, b) not in skip]
if curvatures:
    pairs = [("fhat", "fhat")]
for fam in fams:
    for X, Y in pairs:
        if f"{fam} {X},{Y}" in out:
            continue
        t0 = time.time()
        res, (Theta, uPp, uR, a, b) = R.run(fam, X, Y)
        dT = s_derivative(Theta)
        u = ts_add(uPp, uR)
        rec = {}
        if curvatures:
            rec["cut ratios"] = res["k1 ratios"]
            rec["cut signs"] = res["sigma_m"]
            rec["raw groups"] = list(map(len, (Theta, uPp, uR, a, b)))
            print(fam, "cut checks", rec, flush=True)
        for cdn in ("su2_2+2+1", "su2_3+3+3"):
            CD = ColourData(cdn)
            xk, yk = LETTER_COLOUR[X], LETTER_COLOUR[Y]
            N1 = nsym(numeric_entries(ts_entries(dT), CD, xk, yk))
            N2 = nsym(numeric_entries(ts_entries(Q2site(u)), CD, xk, yk))
            N3 = nsym(numeric_entries(ts_entries(ts_add(a, b)), CD, xk, yk))   # u^{22}(Q x) (zero on all pairs run)
            bad = 0
            for k in set(N1) | set(N2) | set(N3):
                for part in (1, 2):
                    l = N1.get(k, [Poly()] * 3)[part]
                    r = N2.get(k, [Poly()] * 3)[part] - N3.get(k, [Poly()] * 3)[part]
                    if not (l - r).iszero():
                        bad += 1
            rec[cdn] = {"log parts equal": bad == 0, "mismatches": bad}
        rec["dTheta has logs"] = any(not (tr[1].iszero() and tr[2].iszero()) for tr in dT.values())
        rec["u(Qx) zero"] = ts_iszero(ts_add(a, b))
        if not curvatures:
            rec["seconds"] = round(time.time() - t0, 1)
        out[f"{fam} {X},{Y}"] = rec
        print(fam, X, Y, rec, flush=True)
        json.dump(out, open(OUTF, "w"), indent=1)
