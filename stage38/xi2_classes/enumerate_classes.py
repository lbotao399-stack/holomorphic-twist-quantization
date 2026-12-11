#!/usr/bin/env python3
"""Census of one-loop (ring) subgraphs of 1/2{S_0,S_0}_d = Delta_0 with ONE Delta_0 insertion and any number of
S_0 vertices (eq:S0 of Paper I), with external xi-order 2 and superficial degree omega = 4 - sum Delta_can(ext) >= 0.
Antifields never propagate; xi, a are constants (a-vertices a^N d_N Phi Phi^dd have one propagating leg: never on a ring)."""
import itertools
from collections import Counter

from fractions import Fraction as Fr
DIM = {"V": Fr(1), "L": Fr(3, 2), "c": Fr(0), "cb": Fr(2), "D": Fr(2), "xi": Fr(-1, 2),
       "Ld": Fr(5, 2), "Dd": Fr(2), "Vd": Fr(3), "cd": Fr(4)}
PROP = {frozenset(["V"]), frozenset(["L"]), frozenset(["c", "cb"]), frozenset(["D"])}
PROPAG = {"V", "L", "c", "cb", "D"}
# S_0 vertices with >= 2 propagating legs (name: legs)
S0 = {
    "gauge  1/2 g C lbar g^M lam V_M": ["L", "L", "V"],
    "VVV": ["V", "V", "V"],
    "VVVV": ["V", "V", "V", "V"],
    "ghost-gluon -g C V c d c'": ["V", "c", "cb"],
    "BRST_lam g C c lam lam^dd": ["c", "L", "Ld"],
    "BRST_D g C c D D^dd": ["c", "D", "Dd"],
    "BRST_V -g C V c V^dd": ["V", "c", "Vd"],
    "BRST_c g/2 C c c c^dd": ["c", "c", "cd"],
    "mix -i xibar g lam d c'": ["L", "cb", "xi"],
    "F-lam^dd -S^MN xi g C V V lam^dd": ["V", "V", "Ld", "xi"],
    "D^dd vertex g C (xibar g5 g^M lam) V_M D^dd": ["L", "V", "Dd", "xi"],
}
Y = {
    "Y_SUSY (lam^3 xi)": ["L", "L", "L", "xi"],
    "Y_Ld (lam^dd xi xi g C V lam)": ["L", "V", "Ld", "xi", "xi"],
    "Y_Dd (D^dd xi xi lam lam)": ["L", "L", "Dd", "xi", "xi"],
}


def pairs_of(legs):
    idx = [i for i, f in enumerate(legs) if f in PROPAG]
    return [(a, b) for a in idx for b in idx if a != b]


def can(a, b):
    return frozenset([a, b]) in PROP and (a != b or a in ("V", "L", "D"))


import sys
MAXDEPTH = int(sys.argv[1]) if len(sys.argv) > 1 else 6
found = {}
names = list(S0)


def dfs(yname, ylegs, yout, yin, cur_field, seq, ext, depth):
    """ring built from Y.out; cur_field = field type of the last open leg (to be contracted with the next vertex)"""
    nxi = ext.count("xi")
    if nxi > 2:
        return
    if sum(DIM[f] for f in ext if f != "xi") > 5:
        return
    # close the ring on Y.in
    if seq and can(cur_field, ylegs[yin]):
        if nxi == 2:
            omega = 4 - sum(DIM[f] for f in ext)
            if omega >= 0:
                key = (yname, tuple(sorted(Counter(seq).items())), tuple(sorted(ext)))
                found.setdefault(key, (omega, tuple(seq)))
    if depth == MAXDEPTH:
        return
    for s in names:
        legs = S0[s]
        for i, j in pairs_of(legs):
            if not can(cur_field, legs[i]):
                continue
            e2 = ext + [f for k, f in enumerate(legs) if k not in (i, j)]
            dfs(yname, ylegs, yout, yin, legs[j], seq + [s], e2, depth + 1)


for yname, ylegs in Y.items():
    for yout, yin in pairs_of(ylegs):
        ext0 = [f for k, f in enumerate(ylegs) if k not in (yout, yin)]
        dfs(yname, ylegs, yout, yin, ylegs[yout], [], ext0, 0)
for (yname, vs, ext), (omega, seq) in sorted(found.items(), key=lambda x: (x[0][0], -x[1][0], str(x[0]))):
    print(f"omega={omega}  {yname:30s} | S0: {dict(vs)} | ext: {list(ext)}")
