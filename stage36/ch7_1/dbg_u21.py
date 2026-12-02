import sys
sys.path.insert(0, '.')
from oneloop_check import *
E = MarkedEngine("t")
Pt = vadd(P1VEC, P2VEC)
X, Y = "c", "fhat"
Xlc, Ylc = bps_letter(X, vneg(QVEC))[0], bps_letter(Y, vadd(QVEC, Pt))[0]
tot = {}
for (x, cx), (y, cy) in itertools.product(Xlc.items(), Ylc.items()):
    Oseq = [(x, cx, "x"), (y, cy, "y")]
    for kinds, kind in KIND_U21.items():
        for num, tens, outs, tname in bubble_graphs(E, Oseq, 0, 1, {"kB": vadd(QVEC, Pt), "p": Pt}, kinds):
            trip = integrate_bubble(num, kind, Pt)
            k = (kind, tname, outs[0][0], str(tens))
            if k in tot:
                tot[k] = [a + b for a, b in zip(tot[k], trip)]
            else:
                tot[k] = trip
for k, v in tot.items():
    print(k, [str(p) for p in v])
