"""n=2 fan: DR spanning-tree weights w_e = ell_e d_e log U = 1 - (effective resistance of e)/ell_e
(Foster), averaged with the flat measure on R_2 and divided by n, versus the heat-kernel chambers
(line e shortest, Paper II); both columns sum to vol R_2 = 1/24.  Monte Carlo, < 1.5 GB."""
import numpy as np, math, sys
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
N = 4_000_000; batches = int(sys.argv[2]) if len(sys.argv) > 2 else 10
names = ['s0', 's1', 's2', 'c1', 'c2']
inc = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1, 1, 0], [0, -1, 1]], float)   # line -> vertex incidence (root dropped)
S1 = np.zeros(5); S2 = np.zeros(5); C1 = np.zeros(5); tot = 0
for _ in range(batches):
    a = rng.dirichlet([1, 1, 1], N); b = rng.dirichlet([1, 1, 1], N)
    keep = (a[:, 0] * b[:, 1] > a[:, 1] * b[:, 0]) & (a[:, 1] * b[:, 2] > a[:, 2] * b[:, 1])
    a = a[keep]; b = b[keep]; M = len(a)
    A = np.stack([a.sum(1), a[:, 1] + a[:, 2], a[:, 2], np.zeros(M)], 1)
    B = np.stack([np.zeros(M), b[:, 0], b[:, 0] + b[:, 1], b.sum(1)], 1)
    nu = np.stack([A[:, r] * B[:, r + 1] - B[:, r] * A[:, r + 1] for r in range(3)], 1)
    mu = np.stack([a[:, r - 1] * b[:, r] - a[:, r] * b[:, r - 1] for r in (1, 2)], 1)
    t = np.concatenate([1 / nu, np.stack([mu[:, 0] / (nu[:, 0] * nu[:, 1]), mu[:, 1] / (nu[:, 1] * nu[:, 2])], 1)], 1)
    L = np.einsum('ev,ew,me->mvw', inc, inc, 1 / t)                     # weighted Laplacian, conductances 1/t
    Linv = np.linalg.inv(L)
    Reff = np.einsum('ev,mvw,ew->me', inc, Linv, inc)
    W = 1 - Reff / t
    chamber = (t == t.min(1, keepdims=True)).astype(float)
    S1 += W.sum(0); S2 += (W ** 2).sum(0); C1 += chamber.sum(0); tot += N
    # check of the Kirchhoff map: spoke currents of the unit source at v_0 are alpha
    if _ == 0:
        cur = np.einsum('mvw,w->mv', Linv, np.array([1., 0, 0]))
        sp = cur / t[:, :3]
        print("Kirchhoff check (spoke currents = alpha):", np.abs(sp - a).max())
vol = 1 / 4
meanW = S1 / tot * vol / 2; meanC = C1 / tot * vol
err = np.sqrt(S2 / tot - (S1 / tot) ** 2) / math.sqrt(tot) * vol / 2
l2, l3 = math.log(2), math.log(3)
hk = {'s0': (27*l3 - 41*l2 - 1)/72, 's2': (27*l3 - 41*l2 - 1)/72, 's1': (24*l3 - 36*l2 - 1)/72,
      'c1': (3 + 59*l2 - 39*l3)/72, 'c2': (3 + 59*l2 - 39*l3)/72}
print("line  DR (1/2)int_{R_2} w_e  +-       HK chamber (MC)  HK chamber (Paper II)")
for i, n in enumerate(names):
    print(f"{n:4s}  {meanW[i]:.6f}             {err[i]:.1e}   {meanC[i]:.6f}         {hk[n]:.6f}")
print("sums: DR", meanW.sum(), " HK(MC)", meanC.sum(), " HK(exact)", sum(hk.values()), "  1/24 =", 1/24)
print("w_e pointwise sum = 2:", np.abs(W.sum(1) - 2).max())
