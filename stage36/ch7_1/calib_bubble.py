"""calibrate the Wick-form bubble against c135_bubbles.BubbleEngine on component pairs with a nonzero cut bubble"""
import sys
sys.path.insert(0, '.')
from oneloop_bubbles import *
import c135_bubbles as CB
E = MarkedEngine("t")
BE = CB.BubbleEngine(family_op("t", OPS))
P = P1VEC
found = 0
for X, Y in [("phib", "phi"), ("phi", "phib"), ("V0", "V0"), ("V0", "V1"), ("psi+", "psib+"), ("psib+", "psi+"), ("c", "Vd0"[0:2] if False else "V0d"), ("lam+", "lb+"), ("D", "D")]:
    if X not in LETTERS or Y not in LETTERS:
        continue
    ref = BE.bubble([X, Y], Poly.const(ONE), ["x", "y"], None, 0, 1)
    if not ref:
        continue
    for cut, kinds in (("A", ("K", "P")), ("B", ("P", "K"))):
        mine = bubble_graphs(E, [(X, Poly.const(ONE), "x"), (Y, Poly.const(ONE), "y")], 0, 1,
                             {"kB": vadd(QVEC, P), "p": P}, kinds)
        # sum per (output letter, vertex name)
        tm = {}
        for num, tens, outs, tname in mine:
            k = (outs[0][0], tname)
            tm[k] = tm[k] + num if k in tm else num
        tr = {}
        for key, num in ref.items():
            if key[0] != cut:
                continue
            k = (key[1][0][0], key[3])
            tr[k] = tr[k] + num if k in tr else num
        rat = set()
        for k in set(tm) | set(tr):
            a, b = tr.get(k, Poly()), tm.get(k, Poly())
            if a.iszero() and b.iszero():
                continue
            rat.add(1 if (a - b).iszero() else (-1 if (a + b).iszero() else None))
        if rat:
            found += 1
            print(X, Y, "cut", cut, "engine/wick ratios:", rat)
print("cases", found)
