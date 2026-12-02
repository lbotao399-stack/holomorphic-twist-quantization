#!/usr/bin/env python3
"""Stage 34 / complex_rep: classical master equation of the RESTRICTED action (gl(NG) with R = N + Nbar + singlets).

(1) cubic:   M S_3 = 0 for every sector (pure_gauge, gauge_matter, W, Wbar) on every colour triple with a nonzero
             trace (three external modes p1 = b, p2 = c, p3 = -b - c);
(2) quartic: M S_4 + (1/2){S_3, S_3} = 0 on four external modes p1 = b, p2 = c, p3 = q, p4 = -(b+c+q), all three
             channels, intermediate colours summed over all NT^2 components (the filter keeps the allowed ones), ALL
             sectors including W and Wbar (gauge invariance of the restricted W, Wbar), for a list of external colour
             assignments covering gauge-only, gauge-matter, matter-only (Yukawa) channels.
Control: the same with the sign of the bracket flipped must fail on the nonempty cases.
Writes out/cme_checks_NG{NG}_NT{NT}.json
"""
import itertools, json, sys, time
import cr_engine as CE

E, MC, Exact = CE.E, CE.MC, CE.Exact


def cubic(NG, NT):
    CE.configure(NG, NT)
    md = CE.BlockGenModes({"p1": (0, 1, 0), "p2": (0, 0, 1), "p3": (0, -1, -1)})
    S = md.S
    M = E.free_derivation(md, ["p1", "p2", "p3"])
    res = {}
    n = 0
    for c1, c2, c3 in itertools.product(CE.colours(), repeat=3):
        if not CE.trace_nonzero([c1, c2, c3]):
            continue
        md.set_colour("p1", c1); md.set_colour("p2", c2); md.set_colour("p3", c3)
        for sec in CE.SECTORS_ALL:
            V = CE.vertex(md, ["p1", "p2", "p3"], (sec,))
            if not V:
                continue
            n += 1
            r = S.clean(M(V))
            res.setdefault(sec, {"vertices": 0, "nonzero residuals": 0})
            res[sec]["vertices"] += 1
            res[sec]["nonzero residuals"] += bool(r)
    return {"colour triples x sectors with a nonzero vertex": n, "per sector": res}


MODES = {"p1": (0, 1, 0), "p2": (0, 0, 1), "p3": (1, 0, 0), "p4": (-1, -1, -1),
         "s": (0, 1, 1), "t": (1, 1, 0), "u": (1, 0, 1)}
EXT = ["p1", "p2", "p3", "p4"]


def quartic(NG, NT, cols, sectors=CE.SECTORS_ALL):
    CE.configure(NG, NT)
    md = CE.BlockGenModes(MODES)
    S = md.S
    for m, c in zip(EXT, cols):
        md.set_colour(m, c)
    q4 = CE.quartic(md, EXT, sectors)
    M = E.free_derivation(md, EXT)
    MS4 = M(q4)
    br = {}
    chans = [(("p1", "p2"), "s"), (("p1", "p3"), "t"), (("p2", "p3"), "u")]
    for (a, b), x in chans:
        rest = [m for m in EXT if m not in (a, b)]
        for col in CE.colours():
            md.set_colour(x, col)
            if not (CE.trace_nonzero([md.colour[a], md.colour[b], md.colour["-" + x]]) and
                    CE.trace_nonzero([col] + [md.colour[r] for r in rest])):
                continue
            V1 = CE.vertex(md, [a, b, "-" + x], sectors)
            V2 = CE.vertex(md, [x] + rest, sectors)
            if V1 and V2:
                br = S.add(br, E.keep_external(md, E.cut(md, x, V1, V2), EXT))
    out = {}
    for sigma in (1, -1):
        out[sigma] = len(S.clean(S.add(MS4, S.scale(sigma, br))))
    return {"colours": cols, "M S4 terms": len(S.clean(MS4)), "bracket terms": len(S.clean(br)),
            "residual terms sigma=+1 (CME), sigma=-1 (control)": out}


if __name__ == "__main__":
    NG, NT = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 3)
    t0 = time.time()
    res = {"NG": NG, "NT": NT}
    res["cubic M S_3 = 0"] = cubic(NG, NT)
    print(json.dumps(res["cubic M S_3 = 0"]), round(time.time() - t0, 1), flush=True)
    a = NG  # first flavour index
    cases = [((0, 1), (1, 0), (0, 1), (1, 0)),            # gauge only
             ((0, 1), (1, 1), (1, 0), (0, 0)),            # gauge only
             ((0, a), (a, 0), (0, 1), (1, 0)),            # Q Qbar-type legs with gluons
             ((0, a), (a, 1), (1, 0), (0, 0)),
             ((0, a), (a, a), (a, 0), (0, 0)),            # Q S Qt + gauge
             ((a, 0), (0, a), (a, 1), (1, a)),            # four matter legs (Yukawa^2 and D-term channels)
             ((0, a), (a, 0), (0, a), (a, 0)),
             ((a, a), (a, a), (a, 0), (0, a)),
             ((0, a), (a, 1), (1, a), (a, 0))]
    res["quartic CME (all sectors)"] = []
    for cols in cases:
        r = quartic(NG, NT, cols)
        print(r, round(time.time() - t0, 1), flush=True)
        res["quartic CME (all sectors)"].append(r)
    res["seconds"] = round(time.time() - t0, 1)
    CE.dump(CE.OUT / f"cme_checks_NG{NG}_NT{NT}.json", res)
