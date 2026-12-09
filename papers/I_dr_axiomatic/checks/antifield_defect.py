"""Relative sign of the two terms of {S, ((g5 xi) lam^dag)^2} for
S ⊃ 1/2 lam^T C g^mu d_mu lam + (xb g5 g^mu d_mu lam) Ddag   (abelian part, 4d Euclidean),
on a periodic lattice with antisymmetric difference matrices (so integration by parts is exact)."""
import numpy as np, itertools
exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__), 'bulk_defect_4d.py')).read().split('# colour su(2)')[0])          # gammas g, g5, C (C g symmetric), rng
L = 3; sites = list(itertools.product(range(L), repeat=4)); ns = len(sites); idx = {s_: i for i, s_ in enumerate(sites)}
K = []
for mu in range(4):
    k = np.zeros((ns, ns))
    for s_ in sites:
        t = list(s_); t[mu] = (t[mu]+1) % L; k[idx[s_], idx[tuple(t)]] += 0.5
        t = list(s_); t[mu] = (t[mu]-1) % L; k[idx[s_], idx[tuple(t)]] -= 0.5
    K.append(k)                                                     # K^T = -K
xi = rng.normal(size=4) + 1j*rng.normal(size=4); xb = xi @ C
lam = np.arange(ns*4).reshape(ns, 4); Dd = ns*4 + np.arange(ns)     # odd generator ids
# degree-1 Grassmann polynomials as dense coefficient vectors over generators (enough here: {S,G} is linear in odd fields)
ngen = ns*4 + ns
def vec_lam(coef):                     # coef[x, alpha] -> sum coef * lam_alpha(x)
    v = np.zeros(ngen, complex); v[lam.ravel()] = coef.ravel(); return v
# left derivative of S w.r.t. lam_alpha(x), as a degree-1 polynomial:
#  kinetic: 1/2 sum lam^T(x) M K_xy lam(y), M = C g^mu symmetric  ->  (M K lam)(x)_alpha  (both factors contribute equally)
#  D-term: sum_{x,y} (xb g5 g^mu)_beta K_xy lam_beta(y) Ddag(x); lam is the left-most odd factor -> d/dlam_alpha(y) = sum_x (xb g5 g^mu)_alpha K_xy Ddag(x)
w = rng.normal(size=ns) + 1j*rng.normal(size=ns)                    # w(x) = (g5 xi).lam^dag(x), even
v5 = g5 @ xi
dl = np.zeros(ngen, complex)                                       # sum_{x,alpha} (g5 xi)_alpha w(x) dS/dlam_alpha(x)
for mu in range(4):
    M = C @ g[mu]
    for x in range(ns):
        for y in range(ns):
            if K[mu][x, y] == 0: continue
            dl[lam[y]] += w[x] * K[mu][x, y] * (v5 @ M)            # kinetic: (v5^T M K lam)(x)
            dl[Dd[x]] += w[y] * K[mu][x, y] * ((xb @ g5 @ g[mu]) @ v5)   # D-term at site y: sum_x (xb g5 g)K_xy Ddag(x)
# candidate structures, summed against w(x):  T1 = sum_x w(x) xb g5 g^mu (K lam)(x),  T2 = sum_x w(x) (xb g^mu xi)(K Ddag)(x)
T1 = np.zeros(ngen, complex); T2 = np.zeros(ngen, complex)
for mu in range(4):
    for x in range(ns):
        for y in range(ns):
            if K[mu][x, y] == 0: continue
            T1[lam[y]] += w[x] * K[mu][x, y] * (xb @ g5 @ g[mu])
            T2[Dd[y]] += w[x] * K[mu][x, y] * (xb @ g[mu] @ xi)
a = np.vdot(T1, dl) / np.vdot(T1, T1); b = np.vdot(T2, dl) / np.vdot(T2, T2)
print("dS/dlam . (g5 xi) w  =  a*T1 + b*T2 with a =", np.round(a, 10), " b =", np.round(b, 10))
print("residual:", np.abs(dl - a*T1 - b*T2).max(), " -> relative sign b/a =", np.round(b/a, 10))
