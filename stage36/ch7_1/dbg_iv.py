import sys
sys.path.insert(0, '.')
from oneloop_check import *
E = MarkedEngine("t")
iv = term_iv(E, "c", "fhat")
agg = {}
for tens, z1, z2, trip in iv:
    if (z1, z2) != ("c", "lb+"):
        continue
    k = str(tens)
    agg[k] = [a + b for a, b in zip(agg[k], trip)] if k in agg else trip
for k, v in agg.items():
    if not all(p.iszero() for p in v):
        print(k, str(v[0])[:200])
