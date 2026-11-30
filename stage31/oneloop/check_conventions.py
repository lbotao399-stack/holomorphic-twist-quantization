#!/usr/bin/env python3
"""Sign conventions of the Stage 23 engine relative to the article (Ch. 4, Ch. 6), checked exactly on one bubble
product I1 I2 of pure-gauge cubic vertices (fixed colours):
  (i)   Delta_phys(I1 I2) = + {I1, I2}_phys on the line k1   (Delta_phys = -legacy laplacian, {,}_phys = physical_heat)
  (ii)  [M, physical_propagator_k1] = + q^2 Delta_phys        (Stage 23 interval identity)
  (iii) [M, ol_engine.propagate_k1]  = - q^2 Delta_phys        (article: [Q, d_P] = -(Delta_eps - Delta_L))
Together with check_quartic_cme.py (M S_4 + (1/2){S_3,S_3}_phys = 0) this fixes d_P(article) = -physical_propagator."""
import json
from ol_engine import GenModes, vertex, cut, laplacian_cut, propagate, free_derivation, Exact, OUT, dump, MC, \
    edge_space, gf_derivation

md = GenModes({"k1": (1, 0, 0), "k2": (1, -1, 0), "p1": (0, 1, 0)})
S = md.S
md.set_colour("p1", (0, 1)); md.set_colour("k1", (0, 1)); md.set_colour("k2", (1, 1))
I1 = vertex(md, ["-k1", "k2", "p1"], ("pure_gauge",))
I2 = vertex(md, ["k1", "-k2", "-p1"], ("pure_gauge",))
X = S.mul(I1, I2)
br = cut(md, "k1", I1, I2)
lap = laplacian_cut(md, "k1", X)
M = free_derivation(md, ["k1", "-k1"])
q2 = sum((Exact.var(i) * Exact.var(i) for i in range(4)), Exact())
pp = lambda p: MC.physical_propagator(md, edge_space(md, ["k1", "-k1"]), gf_derivation(md, "k1"), p)
c2 = S.sub(S.sub(M(pp(X)), pp(M(X))), S.scale(q2, lap))
c3 = S.add(S.sub(M(propagate(md, "k1", "G0", X)), propagate(md, "k1", "G0", M(X))), S.scale(q2, lap))
res = {"terms": len(br),
       "(i) Delta_phys(I1 I2) = +{I1,I2}_phys": not S.sub(lap, br),
       "(ii) [M, physical_propagator] = +q^2 Delta_phys": not c2,
       "(iii) [M, propagate] = -q^2 Delta_phys": not c3}
print(res)
assert all(v for k, v in res.items() if k != "terms")
dump(OUT / "check_conventions.json", res)
