"""General n fan: DR weights (1/n) int_{R_n} w_e / vol R_n (shares) and HK chamber shares, flat measure.
Importance sampling: beta ~ Dirichlet, ratios sorted -> exact R_n sampling via the (n+1)! tiling."""
import numpy as np, math, sys
n = int(sys.argv[1]); N = int(sys.argv[2]); batches = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
nl = 2 * n + 1
inc = np.zeros((nl, n + 1))
for r in range(n + 1): inc[r, r] = 1
for r in range(1, n + 1): inc[n + r, r - 1] = -1; inc[n + r, r] = 1
SW = np.zeros(nl); SW2 = np.zeros(nl); SC = np.zeros(nl); tot = 0
for _ in range(batches):
    a = rng.dirichlet(np.ones(n + 1), N); b = rng.dirichlet(np.ones(n + 1), N)
    # map every point of Delta x Delta into R_n by the diagonal permutation sorting alpha_r/beta_r decreasingly
    order = np.argsort(-(a / b), axis=1)
    a = np.take_along_axis(a, order, 1); b = np.take_along_axis(b, order, 1)
    A = np.concatenate([np.cumsum(a[:, ::-1], 1)[:, ::-1], np.zeros((N, 1))], 1)          # a_r, r=0..n+1
    B = np.concatenate([np.zeros((N, 1)), np.cumsum(b, 1)], 1)                            # b_r
    nu = A[:, :-1] * B[:, 1:] - B[:, :-1] * A[:, 1:]
    mu = a[:, :-1] * b[:, 1:] - a[:, 1:] * b[:, :-1]
    t = np.concatenate([1 / nu, mu / (nu[:, :-1] * nu[:, 1:])], 1)
    L = np.einsum('ev,ew,me->mvw', inc, inc, 1 / t)
    Linv = np.linalg.inv(L)
    W = 1 - np.einsum('ev,mvw,ew->me', inc, Linv, inc) / t
    C = (t == t.min(1, keepdims=True)).astype(float)
    SW += W.sum(0); SW2 += (W ** 2).sum(0); SC += C.sum(0); tot += N
    if _ == 0: print("pointwise sum w_e - n:", np.abs(W.sum(1) - n).max(), "  min mu:", mu.min())
share = SW / tot / n; err = np.sqrt(SW2 / tot - (SW / tot) ** 2) / math.sqrt(tot) / n
names = [f"s{r}" for r in range(n + 1)] + [f"c{r}" for r in range(1, n + 1)]
volR = 1 / (math.factorial(n) ** 2 * math.factorial(n + 1))
print(f"n={n}, vol R_n = {volR:.6g}; shares of vol R_n (DR weight / HK chamber):")
for i, nm in enumerate(names):
    print(f"  {nm:3s}  DR {share[i]:.6f} +- {err[i]:.1e}   HK {SC[i]/tot:.6f}")
print("  sums:", share.sum(), SC.sum() / tot)
