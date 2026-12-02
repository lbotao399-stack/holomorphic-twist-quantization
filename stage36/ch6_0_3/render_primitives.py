#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- covariant (bispinor) rendering of the Q_std amplitudes, their classes and the explicit
primitives h^(2)_{ac,0} Theta_{t,t'} (eq:two-leg-Theta-homotopy) for the BPS pairs, along QGF_{t,0} (s = t) and
QGF_{1,t'} (s = t').  Units 1/(16 pi^2), couplings stripped, colour keys as in c135_graphs (C, t, W, Wb with slot
labels x, y = letters X, Y; o1, o2 = outputs at V1, V2; k = line 2), letters: c, lb (lambdabar), V+/V- (V_{+-a}),
Vdd+/- (V^{dd +-a}), phib, psib, psi+, Fbd (Fbar^dd), F, lam-d (lambda^{dd -}), ... ; (A)|1 (B)|2 means A at p1
(vertex V1, next to X) and B at p2 (vertex V2).  Writes out/primitives_rendered.json.
"""
import sys, json, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_twosite import *         # noqa
from c135_graphs import TriangleEngine, integrate
from render import render
from ch6_3_allpairs import at_s

PAIRS = [("phib", "psihat"), ("c", "fhat"), ("phib", "fhat"), ("psihat", "fhat"), ("psihat", "psihat"),
         ("fhat", "fhat")]


def main():
    sel = PAIRS if len(sys.argv) < 3 else [(sys.argv[1], sys.argv[2])]
    out = {}
    path = HERE / "out" / "primitives_rendered.json"
    if path.exists():
        out = json.loads(path.read_text())
    ops = gauge_family_ops(1)
    for X, Y in sel:
        t0 = time.time()
        rec = {}
        for fam in ("t", "tp"):
            E = TriangleEngine(family_op(fam, ops))
            r = E.pair(X, Y)
            Th = {}
            for lab, d in r.items():
                for kk, num in d.items():
                    Th = ts_add(Th, {kk: integrate(num, lab[0])})
            hT = h2(Th)
            if fam == "t":
                rec["Theta_std (s=0)"] = render(at_s(Th, 0))
                rec["class (all s)"] = render(IPIP(Th))
                rec["h2 Theta_{t,0} (s = t)"] = render(hT)
                rec["h2 Theta_std (t=0)"] = render(at_s(hT, 0))
            else:
                rec["Theta_{1,t'} (s = t')"] = render(Th)
                rec["h2 Theta_{1,t'} (s = t')"] = render(hT)
                rec["Theta_split (t'=1)"] = render(at_s(Th, 1))
        rec["seconds"] = round(time.time() - t0, 1)
        out[f"{X},{Y}"] = rec
        print(X, Y, rec["seconds"], "s", flush=True)
        path.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
