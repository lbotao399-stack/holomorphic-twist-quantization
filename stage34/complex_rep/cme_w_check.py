#!/usr/bin/env python3
"""Stage 34 / complex_rep: nontrivial cancellation in the quartic CME on the Yukawa-gauge channel of the restricted
theory: legs Q (0,a), S (a,a), Qt (a,0), ghost/gauge (0,0); the three channels and the W / Wbar sectors separately.
Shows that the individual brackets {S_3^W, S_3^gauge-matter} are nonzero and cancel in the sum (gauge invariance
of the restricted W and Wbar)."""
import json, itertools
import cr_engine as CE
import cme_checks as CC
E = CE.E

def run(NG=2, NT=3):
    CE.configure(NG, NT)
    a = NG
    md = CE.BlockGenModes(CC.MODES)
    S = md.S
    cols = ((0, a), (a, a), (a, 0), (0, 0))
    for m, c in zip(CC.EXT, cols):
        md.set_colour(m, c)
    chans = [(("p1", "p2"), "s"), (("p1", "p3"), "t"), (("p2", "p3"), "u")]
    out = {}
    for secW in ("W", "Wbar"):
        tot = {}
        parts = {}
        for (x, y_), z in chans:
            rest = [m for m in CC.EXT if m not in (x, y_)]
            ch = {}
            for col in CE.colours():
                md.set_colour(z, col)
                for s1, s2 in ((secW, "gauge_matter"), ("gauge_matter", secW)):
                    V1 = CE.vertex(md, [x, y_, "-" + z], (s1,))
                    V2 = CE.vertex(md, [z] + rest, (s2,))
                    if V1 and V2:
                        ch = S.add(ch, E.keep_external(md, E.cut(md, z, V1, V2), CC.EXT))
            parts[z] = len(S.clean(ch))
            tot = S.add(tot, ch)
        out[secW] = {"nonzero terms per channel": parts, "terms in the sum": len(S.clean(tot))}
    return out

if __name__ == "__main__":
    r = run()
    print(json.dumps(r))
    CE.dump(CE.OUT / "cme_w_check.json", r)
