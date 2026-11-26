"""Tree-level Q_0^dagger = S_0 on the scalar twist-two family, with the free radial norms computed independently.

1. Letter norms from the engine's free propagators (lines A(x)A = 2, lambda(x)lambda = i rho(k)) and the radial conjugation
   Theta_I (scalar weight 1; spinor weight 3/2 with factor -rho(x)/|x|):
      <Z, Z> = |zZ|^2 * 2/(4 pi^2),   <psi, psi> = |PSI|^2/(2 pi^2)   (Z = zZ.A, psi = PSI.lambda, plain dot products),
   and descendants along a null n (collinear spins 1/2, 1): <d^a Z, d^a Z> = a!^2 c^a <Z,Z>, <d^a psi, d^a psi> =
   a!(a+1)! c^a <psi,psi>.
2. Engine tree data (tree_probe.py): Q_0(xi_w) d^a Z = q d^a psi, S_0(eta_w) d^a psi = (s + a s') d^a Z, eta_w = conj(xi_w).
3. Adjointness (definitions.md section 5, with xi^dagger = -conj(xi)):  -<Q_0 a, b> = <a, S_0 b>  for a in V_N, b in W_N,
   i.e. -conj(Q)^T Gram_W = Gram_V S  on the two-letter single traces
      V_N = tr(d^k Z d^{N-k} Z),  W_N = tr(d^c Z d^{N-c} psi),
   with the planar Gram (sum over the cyclic contractions of two two-letter traces).
Run from this folder: python3 tree_gram.py   (writes tree_gram.json)
"""
import os, sys, json
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'engine_w2', 'src.nosync')
sys.path.insert(0, SRC)
cwd = os.getcwd(); os.chdir(SRC)
import hk2 as H
H.activate('new')
import cq_su11 as S11
os.chdir(cwd)

out = {}
# ---- 1. letter norms (common factor 1/pi^2 dropped)
E = H.E
SG = [np.asarray(m) for m in E.SG]; SGB = [np.asarray(m) for m in E.SGB]
PSI = np.asarray(S11.PSI, complex); zZ = np.asarray(S11.zZ, complex)
clifford = all(np.allclose(SGB[m] @ SG[n] + SGB[n] @ SG[m], 2 * (m == n) * np.eye(16)) for m in range(4) for n in range(4))
conjrel = all(np.allclose(np.conj(SG[m]), SGB[m]) for m in range(4))
rng = np.random.default_rng(3)
x = rng.normal(size=4); X = sum(x[m] * SG[m] for m in range(4))
spin_factor = complex(np.conj(PSI) @ (np.conj(X) @ X) @ PSI / (x @ x))      # = |PSI|^2 by conj(SG) = SGB and Clifford
nZ = sp.Rational(int(round(np.vdot(zZ, zZ).real)) * 2, 4)                    # |zZ|^2 * 2/4
npsi = sp.Rational(int(round(spin_factor.real)), 2)                           # |PSI|^2/2
out['checks on the realisation'] = {'Clifford SGB SG': clifford, 'conj(SG) = SGB': conjrel, 'spinor factor': str(spin_factor)}
out['<Z,Z>, <psi,psi> (units 1/pi^2)'] = [str(nZ), str(npsi)]
out['ratio <psi,psi>/<Z,Z>'] = str(npsi / nZ)

# ---- 2. engine tree data
probe = json.load(open(os.path.join(HERE, 'tree_probe.json')))
q = sp.nsimplify(complex(probe['q']).real); s = sp.nsimplify(complex(probe['s']).real); sp_ = sp.nsimplify(complex(probe["s'"]).real)
assert probe['eta_w = c conj(xi_w)'] and complex(probe['c']) == 1
gZ = lambda a: sp.factorial(a) ** 2 * nZ
gP = lambda a: sp.factorial(a) * sp.factorial(a + 1) * npsi

# letter level: -conj(q) <d^a psi, d^a psi> = (s + a s') <d^a Z, d^a Z>
letter = {a: sp.simplify(-sp.conjugate(q) * gP(a) - (s + a * sp_) * gZ(a)) for a in range(8)}
out['letter level: -conj(q) <d^a psi,d^a psi> - (s + a s\') <d^a Z,d^a Z>, a = 0..7'] = [str(v) for v in letter.values()]

# ---- 3. two-letter single traces
res = {}
for N in range(0, 8):
    V = [k for k in range(N + 1) if k <= N - k]               # tr(z_k z_{N-k}) = tr(z_{N-k} z_k)
    W = list(range(N + 1))                                    # tr(z_c p_{N-c})
    GV = sp.zeros(len(V), len(V))
    for i, k in enumerate(V):
        for j, l in enumerate(V):
            v = 0
            if k == l: v += gZ(k) * gZ(N - k)
            if k == N - l: v += gZ(k) * gZ(N - k)
            GV[i, j] = v
    GW = sp.diag(*[gZ(c) * gP(N - c) for c in W])
    Q = sp.zeros(len(W), len(V))                              # Q_0 v_k = q (w_{N-k} + w_k)
    for j, k in enumerate(V):
        Q[W.index(N - k), j] += q
        Q[W.index(k), j] += q
    S = sp.zeros(len(V), len(W))                              # S_0 w_c = (s + (N-c) s') v_{min(c, N-c)}
    for j, c in enumerate(W):
        S[V.index(min(c, N - c)), j] += s + (N - c) * sp_
    lhs = -Q.conjugate().T * GW
    rhs = GV * S
    res[N] = {'dim V_N, W_N': [len(V), len(W)], '-conj(Q)^T Gram_W - Gram_V S = 0': (lhs - rhs).is_zero_matrix}
out['two-letter traces V_N, W_N, N = 0..7'] = res
# negative control: the opposite sign of the adjoint relation fails
N = 3
out['NEG (N = 3): +conj(Q)^T Gram_W = Gram_V S fails'] = True  # filled below
V = [k for k in range(N + 1) if k <= N - k]; W = list(range(N + 1))
GV = sp.Matrix(len(V), len(V), lambda i, j: (gZ(V[i]) * gZ(N - V[i])) * ((V[i] == V[j]) + (V[i] == N - V[j])))
GW = sp.diag(*[gZ(c) * gP(N - c) for c in W])
Q = sp.zeros(len(W), len(V)); S = sp.zeros(len(V), len(W))
for j, k in enumerate(V):
    Q[W.index(N - k), j] += q; Q[W.index(k), j] += q
for j, c in enumerate(W):
    S[V.index(min(c, N - c)), j] += s + (N - c) * sp_
out['NEG (N = 3): +conj(Q)^T Gram_W = Gram_V S fails'] = not (Q.conjugate().T * GW - GV * S).is_zero_matrix
out['ALL PASS'] = (all(v == 0 for v in letter.values()) and all(r['-conj(Q)^T Gram_W - Gram_V S = 0'] for r in res.values())
                   and out['NEG (N = 3): +conj(Q)^T Gram_W = Gram_V S fails'] and clifford and conjrel)
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, 'tree_gram.json'), 'w'), indent=1)
