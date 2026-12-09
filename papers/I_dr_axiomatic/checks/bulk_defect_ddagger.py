"""Grassmann check of the lambda-lambda-D^dagger term of (1/2){S,S} for
S ⊃ -i (xb g_M lam^A) Vdag^M_A + (xb g5 g^M (nabla_M lam)^A) Ddag_A,  (nabla lam)^A ⊃ g C^A_BC V^B lam^C,
bracket {F,G} = d_rF/dPhi^dag d_lG/dPhi - d_rF/dPhi d_lG/dPhi^dag (Axiom 2.4). V even; lam, Vdag, Ddag odd."""
import numpy as np, itertools
rng = np.random.default_rng(1)

def cliff(n):                       # Euclidean Clifford generators for dimension n (even), 2^(n/2) square
    sx, sy, sz = np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.array([[1,0],[0,-1]])
    gs = []
    k = n//2
    for j in range(k):
        for s_ in (sx, sy):
            m = np.array([[1]])
            for i in range(k):
                m = np.kron(m, sz if i < j else (s_ if i == j else np.eye(2)))
            gs.append(m)
    return gs
DIM = 6
g = cliff(DIM)
g5 = g[0]@g[1]@g[2]@g[3]
N = g[0].shape[0]
C = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))   # the bracket check is independent of C
print("dim", DIM, "spinor", N, "C antisym:", np.allclose(C, -C.T), " C g5 = g5^T C:", np.allclose(C@g5, g5.T@C))
xi = rng.normal(size=N) + 1j*rng.normal(size=N); xb = xi @ C
# colour su(2): C^A_BC = eps_ABC
eps = np.zeros((3,3,3))
for a,b,c in itertools.permutations(range(3)):
    eps[a,b,c] = np.linalg.det(np.eye(3)[[a,b,c]])
# Grassmann algebra: dict {tuple of generator ids (sorted): coeff}
def mul(P, Q):
    R = {}
    for a, x in P.items():
        for b, y in Q.items():
            if set(a) & set(b): continue
            w = list(a + b); sign = 1
            for i in range(len(w)):                      # bubble sort, count swaps
                for j in range(len(w)-1-i):
                    if w[j] > w[j+1]: w[j], w[j+1] = w[j+1], w[j]; sign = -sign
            R[tuple(w)] = R.get(tuple(w), 0) + sign*x*y
    return R
def add(*Ps):
    R = {}
    for P in Ps:
        for k, v in P.items(): R[k] = R.get(k, 0) + v
    return {k: v for k, v in R.items() if abs(v) > 1e-12}
def sc(c, P): return {k: c*v for k, v in P.items()}
def dl(P, gen):                                          # left derivative
    R = {}
    for k, v in P.items():
        if gen in k:
            i = k.index(gen); R[k[:i]+k[i+1:]] = R.get(k[:i]+k[i+1:], 0) + (-1)**i * v
    return R
def dr(P, gen):                                          # right derivative
    R = {}
    for k, v in P.items():
        if gen in k:
            i = k.index(gen); R[k[:i]+k[i+1:]] = R.get(k[:i]+k[i+1:], 0) + (-1)**(len(k)-1-i) * v
    return R
gid = itertools.count()
lam = [[next(gid) for al in range(N)] for A in range(3)]
Vdag = [[next(gid) for A in range(3)] for M in range(DIM)]
Ddag = [next(gid) for A in range(3)]
def lin(vec, A): return {(lam[A][al],): vec[al] for al in range(N) if abs(vec[al]) > 1e-14}
X = [[lin(xb@g[M], A) for A in range(3)] for M in range(DIM)]         # xb g_M lam^A
Y = [[lin(xb@g5@g[M], A) for A in range(3)] for M in range(DIM)]      # xb g5 g^M lam^A (Euclidean: g^M = g_M)
# S pieces.  V even: S_V-part = sum V_M^B * W_M^B with W = g C^A_BC (xb g5 g^M lam^C) Ddag_A  (V at the far left)
W = [[add(*[sc(eps[A,B,Cc], mul(Y[M][Cc], {(Ddag[A],): 1})) for A in range(3) for Cc in range(3)]) for B in range(3)] for M in range(DIM)]
S_vd = add(*[sc(-1j, mul(X[M][A], {(Vdag[M][A],): 1})) for M in range(DIM) for A in range(3)])
# {S,S} V-channel: d_r S/dVdag * d_l S/dV  -  d_r S/dV * d_l S/dVdag   (d_l S/dV = d_r S/dV = W since V is even)
SS = add(*[add(mul(dr(S_vd, Vdag[M][B]), W[M][B]), sc(-1, mul(W[M][B], dl(S_vd, Vdag[M][B])))) for M in range(DIM) for B in range(3)])
half = sc(0.5, SS)
reader = add(*[sc(-1j*eps[A,B,Cc], mul(mul(X[M][B], Y[M][Cc]), {(Ddag[A],): 1})) for M in range(DIM) for A in range(3) for B in range(3) for Cc in range(3)])
latex  = add(*[sc(-1j*eps[A,B,Cc], mul(mul(Y[M][Cc], X[M][B]), {(Ddag[A],): 1})) for M in range(DIM) for A in range(3) for B in range(3) for Cc in range(3)])
def dist(P, Q): return max([abs(v) for v in add(P, sc(-1, Q)).values()] + [0])
print("norm of (1/2){S,S}|lam lam Ddag:", max(abs(v) for v in half.values()))
print("|half - reader| =", dist(half, reader), "   |half - latex| =", dist(half, latex))
