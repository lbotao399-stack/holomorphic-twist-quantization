#!/usr/bin/env python3
"""Quartic CME (sector pure_gauge: pure-gauge cubic and quartic vertices only; with_matter: all gauge and
gauge-matter vertices) of the manuscript action with the quartic vertices of ol_engine.quartic:
     M S_4 + sigma (1/2){S_3,S_3}_0 = 0   on four external modes p1=b, p2=c, p3=q, p4=-(b+c+q),
with all three channels (s=b+c, t=b+q, u=c+q) available as intermediate modes.  Reports which sigma works,
for the pure-gauge sector and the gauge-matter sector, on one colour component (all four colours distinct
elementary matrices of gl(2) and all 2^k internal colours summed)."""
import itertools, json, sys, time
from ol_engine import GenModes, vertex, quartic, free_derivation, keep_external, Exact, OUT, dump, MC

MODES = {"p1": (0, 1, 0), "p2": (0, 0, 1), "p3": (1, 0, 0), "p4": (-1, -1, -1),
         "s": (0, 1, 1), "t": (1, 1, 0), "u": (1, 0, 1)}
EXT = ["p1", "p2", "p3", "p4"]


def run(sector, cols):
    VS = ("pure_gauge",) if sector == "pure_gauge" else ("pure_gauge", "gauge_matter")
    QS = ("pure_gauge",) if sector == "pure_gauge" else ("pure_gauge", "gauge_matter")
    md = GenModes(MODES)
    S = md.S
    for m, c in zip(EXT, cols):
        md.set_colour(m, c)
    q4 = quartic(md, EXT, QS)
    M = free_derivation(md, EXT)
    MS4 = M(q4)
    br = {}
    # channels: (pair of externals, intermediate mode carrying -(sum of the pair) at the first vertex)
    chans = [(("p1", "p2"), "s"), (("p1", "p3"), "t"), (("p2", "p3"), "u")]
    for (a, b), x in chans:
        rest = [m for m in EXT if m not in (a, b)]
        for i, j in itertools.product(range(2), repeat=2):
            md.set_colour(x, (i, j))
            # first vertex at (a, b, -x) : momenta a + b - x = 0 ; second at (x, rest)
            V1 = vertex(md, [a, b, "-" + x], VS)
            V2 = vertex(md, [x] + rest, VS)
            from ol_engine import cut
            br = S.add(br, keep_external(md, cut(md, x, V1, V2), EXT))
    # (1/2){S3,S3} = {V1,V2} summed over channels (each unordered pair of vertices once)
    res = {}
    for sigma in (1, -1):
        r = S.add(MS4, S.scale(sigma, br))
        res[sigma] = len(r)
    return {"sector": sector, "colours": cols, "M S4 terms": len(MS4), "bracket terms": len(br),
            "residual terms for sigma=+1,-1": res}


if __name__ == "__main__":
    out = []
    t0 = time.time()
    for sector in ("pure_gauge", "with_matter"):
        for cols in [((0, 1), (1, 0), (0, 1), (1, 0)), ((0, 1), (1, 1), (1, 0), (0, 0))]:
            r = run(sector, cols)
            print(r, round(time.time() - t0, 1), flush=True)
            out.append(r)
    dump(OUT / "check_quartic_cme.json", out)
