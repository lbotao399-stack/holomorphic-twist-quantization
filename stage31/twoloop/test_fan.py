#!/usr/bin/env python3
"""Check: the generic engine (graphs.py) on the fan diagram reproduces stage24/q2_fan.py amplitude by amplitude
(same momenta, every cut position).  Usage: python3 test_fan.py word [key]"""
import sys, time
from fractions import Fraction as Fr
import sympy as sp
import graphs as GR
import q2_fan as Q2F

word = tuple((sys.argv[1] if len(sys.argv) > 1 else "b,b,b").split(","))
key = sys.argv[2] if len(sys.argv) > 2 else "GS"
t0 = time.time()
cfg = Q2F.CONFIGS[0]
k0, k1, k2, p1 = cfg
p2 = tuple(-a + b + c + d for a, b, c, d in zip(p1, k0, k1, k2))
fanG = [(G, e) for G, e in GR.all_diagrams() if G["key"][0] and GR.name(G).startswith("n3=3") and
        sorted(G["matching"]) == sorted([(("O", "X0"), ("a0", 0)), (("O", "X1"), ("a2", 0)), (("O", "X2"), ("a1", 0)),
                                         (("a0", 1), ("a2", 1)), (("a1", 1), ("a2", 2))])]
G, emb = fanG[0]
gr = GR.Graph(G, emb, {"X0": k0, "X1": k1}, p1, p2, keys=(key,))
print("lines", gr.md.lines, {l: gr.md.mom[l] for l in gr.labels}, flush=True)
fan = Q2F.Fan(2, cfg, keys=(key,))
O, odd = gr.operator(word)
O2, _ = fan.operator(word)
# map: q2_fan edges k0,k1,k2,r1,r2 <-> my labels by momentum
lab_of = {}
for e in fan.md.edges:
    m = fan.md.mom[e]
    for l in gr.labels:
        if gr.md.mom[l] == m or gr.md.mom[l] == tuple(-x for x in m):
            lab_of[e] = l
print("edge map", lab_of, flush=True)
assert set(lab_of) == set(fan.md.edges) and set(lab_of.values()) == set(gr.labels)
for e in fan.md.edges:
    W1 = gr.cls(gr.amplitude(O, lab_of[e], key))
    W2 = fan.numerator_class(fan.amplitude(O2, e, key))
    same = set(W1) == set(W2) and all(sp.expand(W1[k] - W2[k]) == 0 for k in W1)
    print(e, "same:", same, {k: str(v) for k, v in W1.items()}, f"[{time.time() - t0:.0f}s]", flush=True)
    assert same, (e,W1,W2)
