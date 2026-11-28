"""print, per (colour key, signature) of a family/channel, the Feynman nodes of Q_X and the degrees of the prefactor"""
import sys, sympy as sp, dpost as DP
X, Y, ch = sys.argv[1:4]
data = DP.load(X, Y, ch)
pre = DP.prefactors(data)
for (ck, sig), P in pre.items():
    if P == 0:
        continue
    n, lines, slots = sig
    def node(letter, i):
        tot = [0, 0]
        for (L, w, sk, Pv) in slots:
            if L != letter:
                continue
            ww = 1 if w == "1" else sp.Symbol("s")
            ski, Pi = lines[i]
            Q = [Pv[j] - sk * ski * Pi[j] for j in range(len(Pv))]
            tot = [tot[0] + ww * Q[0], tot[1] + ww * Q[1]]
        return tuple(tot)
    ws = sorted({w for (_, w, _, _) in slots})
    Pp = sp.Poly(P, *DP.xs[:n], *DP.al, *DP.be, DP.s_)
    dx = max(sum(m[:n]) for m in Pp.monoms()); dab = max(sum(m[n:n + 4]) for m in Pp.monoms())
    print("one-site" if ck[1] else "two-site", ck, "n=%d" % n, "w", ws, "X nodes", [node("X", i) for i in range(n)],
          "x-deg", dx, "al/be-deg", dab)
