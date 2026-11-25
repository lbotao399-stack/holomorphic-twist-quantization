"""Stage 21: one-loop graphs with superpotential vertices in the N=4 matter content, every external leg FREE
(not projected): bubbles and triangles, split-gauge lines, with or without one heat-kernel line.
Prediction of the charge argument: every output term has chi >= 2 x (number of W vertices); so none of it can
enter a graph whose external legs are on cohomology.  Also recorded: whether such outputs are non-zero at all.
"""
from common3 import *
import json, time

if __name__ == "__main__":
    t0, log = time.time(), {}
    cp, ok = solve_couplings()
    ds = split3()
    # ---- bubbles: v1 at (p, k, m), v2 at (-p, -k, -m); lines on k and m
    p, k = MOM[0], MOM[1]
    m = neg4(add4(p, k))
    md, S = make({p: (1, 2), k: (2, 3), m: (3, 1)})
    modes = [p, k, m]
    full1 = vertex(md, S, modes, cp, Fr(1), Fr(1))
    W1 = clean(S.add(full1, S.scale(-1, vertex(md, S, modes, cp, 0, Fr(1)))))
    nmodes = [neg4(q) for q in modes]
    full2 = vertex(md, S, nmodes, cp, Fr(1), Fr(1))
    W2 = clean(S.add(full2, S.scale(-1, vertex(md, S, nmodes, cp, 0, Fr(1)))))
    Ls = {"split": lambda q: line_op(md, S, ds, q, "Gsplit"), "heat": lambda q: heat_line(md, S, q)}
    bub = {}
    for vtag, (a_, b_) in {"W x full": (W1, full2), "W x W": (W1, W2)}.items():
        prod = S.mul(a_, b_)
        for ltag, (lk, lm) in {"split-split": ("split", "split"), "heat on k": ("heat", "split"), "heat on m": ("split", "heat")}.items():
            out = clean(Ls[lk](k)(Ls[lm](m)(prod)))
            bub[f"{vtag}, {ltag}"] = {"terms": len(out), "charges": sorted({charge(mo) for mo in out}),
                                      "leg types": names(md, out)[:6]}
    log["bubbles"] = bub
    print(json.dumps(bub, default=str)[:3000], f"[{time.time() - t0:.0f}s]", flush=True)
    # ---- triangles: w1 (e1, a, c), w2 (e2, -a, b), w3 (e3, -b, -c); W at w1, full vertices at w2, w3
    e1, e2, a = MOM[0], MOM[1], MOM[2]
    e3 = neg4(add4(e1, e2))
    c = neg4(add4(e1, a))
    b = add4(a, neg4(e2))
    md, S = make({e1: (1, 2), e2: (2, 3), e3: (3, 1), a: (2, 4), b: (3, 4), c: (4, 1)})
    w1 = clean(S.add(vertex(md, S, [e1, a, c], cp, Fr(1), Fr(1)), S.scale(-1, vertex(md, S, [e1, a, c], cp, 0, Fr(1)))))
    w2 = vertex(md, S, [e2, neg4(a), b], cp, Fr(1), Fr(1))
    w3 = vertex(md, S, [e3, neg4(b), neg4(c)], cp, Fr(1), Fr(1))
    Ls = {"split": lambda q: line_op(md, S, ds, q, "Gsplit"), "heat": lambda q: heat_line(md, S, q)}
    tri = {}
    for ltag, (la, lb, lc) in {"split x3": ("split", "split", "split"), "heat on a": ("heat", "split", "split"),
                               "heat on b": ("split", "heat", "split"), "heat on c": ("split", "split", "heat")}.items():
        P12 = clean(Ls[la](a)(S.mul(w1, w2)))
        out = clean(Ls[lb](b)(Ls[lc](c)(S.mul(P12, w3)))) if P12 else {}
        tri[ltag] = {"terms": len(out), "charges": sorted({charge(mo) for mo in out}), "leg types": names(md, out)[:6]}
        print("triangle", ltag, tri[ltag]["terms"], tri[ltag]["charges"], f"[{time.time() - t0:.0f}s]", flush=True)
    log["triangles with one W vertex"] = tri
    allch = [ch for d in (bub, tri) for v in d.values() for ch in v["charges"]]
    log["every output has chi >= 2"] = all(ch >= 2 for ch in allch)
    log["time (s)"] = round(time.time() - t0, 1)
    print(log["every output has chi >= 2"], flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "w_loops3.json"), "w"), indent=1, default=str)
