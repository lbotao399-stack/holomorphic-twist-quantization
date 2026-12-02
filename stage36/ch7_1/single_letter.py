#!/usr/bin/env python3
r"""Stage 36 / ch7_1 -- the single-letter part of the one-loop transport relation.  On one letter Y,
s_1 Y = 0 and the graphs through Y give u^{11} = 0, so  d_t s_1 = [s_0, u_1]  restricted to one letter reads
  0 = Q u^{11} Y - u^{11} Q Y - u^{21}(s_0^{(1)} Y),
with u^{11} the single-letter part of u_1.  If u^{21}(s_0^{(1)} Y) != 0, then u^{11} != 0: the transport contains
{J^loc_{1,t}, .}, the local dt-action of the family.  This script evaluates u^{21}(s_0^{(1)} Y) (marked bubble on the
two letters of s_0^{(1)} Y, output at p1) for the four BPS letters along both segments.
Output: out/single_letter.json"""
import sys, json, itertools
sys.path.insert(0, '.')
from oneloop_check import *          # noqa


def u21_s0(E, Y):
    q = QVEC
    res = {}
    Ylc = bps_letter(Y, P1VEC)[0]
    for (y, cy) in Ylc.items():
        for c, t2, (L1, L2) in s0_bilinear(E, y, P1VEC, vneg(q), vadd(q, P1VEC)):
            t2n = (t2[0], ["y" if l == "zs" else ("d1" if l == "a1" else "d2") for l in t2[1]])
            Oseq = [(L1, c * cy, "d1"), (L2, Poly.const(ONE), "d2")]
            for tens, outs, trip in u21_terms(E, Oseq, 0, 1, {"kB": vadd(q, P1VEC), "p": P1VEC}, P1VEC):
                k = (outs[0][0], str(sorted(map(str, tens + [t2n]))))
                res[k] = [a + b for a, b in zip(res[k], trip)] if k in res else trip
    return {k: [str(p) for p in v] for k, v in res.items() if not all(p.iszero() for p in v)}


if __name__ == "__main__":
    out = {}
    for fam in ("t", "tp"):
        E = MarkedEngine(fam)
        for Y in BPS:
            r = u21_s0(E, Y)
            out[f"{fam} {Y}"] = {"nonzero": bool(r), "terms": {f"{k[0]} | {k[1]}": v for k, v in r.items()}}
            print(fam, Y, "u21(s0 Y) nonzero:", bool(r), len(r), flush=True)
    (OUT / "single_letter.json").write_text(json.dumps(out, indent=1))
