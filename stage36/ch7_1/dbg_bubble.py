import sys, itertools
sys.path.insert(0, '.')
from oneloop_u1 import *
from c135_graphs import _par, contract, subst_k, vneg
from c135_graphs import vadd, QVEC, P1VEC
KA = QVEC; KB = vadd(QVEC, P1VEC)
LM = {"kA": KA, "-kA": vneg(KA), "kB": KB, "-kB": vneg(KB)}
fam, X, Y = sys.argv[1], sys.argv[2], sys.argv[3]
E = MarkedEngine(fam)
Xlc = bps_letter(X, vneg(KA))[0]; Ylc = bps_letter(Y, KB)[0]
def kn(name, u, v, mk):
    N = E.T[name].get((u, v))
    return None if N is None else subst_k(N, LM[mk])
tot = {}
for (x, cx), (y, cy) in itertools.product(Xlc.items(), Ylc.items()):
    for ti, T in enumerate(E.terms):
        for a, b in itertools.permutations(range(3), 2):
            e = 3 - a - b
            for kinds in (("K", "Pp"), ("Pp", "K"), ("dG", "P"), ("P", "dG"), ("K", "P"), ("P", "K")):
                seq = [(x, ("o", 0)), (y, ("o", 1))] + [(T.letters[i], ("v", i)) for i in range(3)]
                legs = {"A": (("o", 0), ("v", a)), "B": (("v", b), ("o", 1))}
                legmom = {("o", 0): "-kA", ("v", a): "kA", ("v", b): "-kB", ("o", 1): "kB"}
                sign, kern, ok = 1, Poly.const(1), True
                order = ("A", "B") if kinds[0] in ("K", "dG") else ("B", "A")
                for line in order:
                    name = kinds[0] if line == "A" else kinds[1]
                    la, lb = legs[line]
                    ia = next(i for i, z in enumerate(seq) if z[1] == la)
                    ib = next(i for i, z in enumerate(seq) if z[1] == lb)
                    if E.TPAR[name] and _par(seq, 0, min(ia, ib)) % 2:
                        sign = -sign
                    s, left, right, seq = contract(seq, la, lb)
                    sign *= s
                    Pv = kn(name, left[0], right[0], legmom[right[1]])
                    if Pv is None:
                        ok = False; break
                    kern = kern * Pv
                if not ok:
                    continue
                lm = [None]*3; lm[a], lm[b], lm[e] = KA, vneg(KB), P1VEC
                num = (kern * cx * cy * T.momentum_factor(lm)).scale(sign)
                if num.iszero():
                    continue
                key = (kinds, T.name, seq[0][0])
                tot[key] = tot[key] + num if key in tot else num
nz = {k: v for k, v in tot.items() if not v.iszero()}
print(fam, X, Y, "nonzero bubble numerators (kinds, vertex, output):", len(nz))
for k, v in list(nz.items())[:30]:
    print(k, len(v))
