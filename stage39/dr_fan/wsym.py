import sympy as sp, sys
n = int(sys.argv[1])
al = sp.symbols(f'a0:{n+1}', positive=True); be = sp.symbols(f'b0:{n+1}', positive=True)
A = [sum(al[j] for j in range(r, n + 1)) for r in range(n + 2)]
B = [sum(be[j] for j in range(0, r)) for r in range(n + 2)]
nu = [A[r] * B[r + 1] - B[r] * A[r + 1] for r in range(n + 1)]
mu = [None] + [al[r - 1] * be[r] - al[r] * be[r - 1] for r in range(1, n + 1)]
t = [1 / nu[r] for r in range(n + 1)] + [mu[r] / (nu[r - 1] * nu[r]) for r in range(1, n + 1)]
inc = sp.zeros(2 * n + 1, n + 1)
for r in range(n + 1): inc[r, r] = 1
for r in range(1, n + 1): inc[n + r, r - 1] = -1; inc[n + r, r] = 1
L = sp.zeros(n + 1, n + 1)
for e in range(2 * n + 1):
    L += inc[e, :].T * inc[e, :] / t[e]
Li = L.inv()
sub = {al[0]: 1 - sum(al[1:]), be[0]: 1 - sum(be[1:])}
for e in range(2 * n + 1):
    w = 1 - (inc[e, :] * Li * inc[e, :].T)[0, 0] / t[e]
    w = sp.factor(sp.simplify(w))
    print(('s%d' % e) if e <= n else ('c%d' % (e - n)), ':', w)
