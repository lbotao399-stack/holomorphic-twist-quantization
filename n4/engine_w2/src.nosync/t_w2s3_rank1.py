"""W1-type pair in S_+ (x) W from weight vectors: simultaneous eigenvectors of the Lorentz Cartan rho_0 rho_1 and the R Cartans
rho_4 rho_5, rho_6 rho_7, rho_8 rho_9 on the P subspace are rank one (u (x) w); xi_0 = u_+ (x) w, xi' = u_- (x) w (same R weight):
Gamma(xi_0, xi')^M = 0 for all M, B_V(xi_0, xi') != 0.  Exact Gaussian-rational vectors (sympy)."""
import json, os, numpy as np, sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
SB = [sp.Matrix(np.asarray(m)) for m in HO.S1.SB]; SS = [sp.Matrix(np.asarray(m)) for m in HO.S1.SS]
G5 = sp.Matrix(np.asarray(HO.S1.G5S))
def nz(M): return M.applyfunc(lambda z: sp.nsimplify(complex(z).real) + sp.I * sp.nsimplify(complex(z).imag))
SB = [nz(m) for m in SB]; SS = [nz(m) for m in SS]; G5 = nz(G5)
P = (sp.eye(16) + G5) / 2
ops = [SS[0] * SB[1], SS[4] * SB[5], SS[6] * SB[7], SS[8] * SB[9]]
basis = [P.col(j) for j in range(16)]
Vp = sp.Matrix.hstack(*[c for c in P.columnspace()])
# simultaneous eigenvectors inside P
vecs = [Vp]
for O in ops:
    new = []
    for V in vecs:
        A = (V.pinv() * O * V).applyfunc(sp.nsimplify) if V.shape[1] > 0 else None
        for ev, mult, evs in A.eigenvects():
            W = sp.Matrix.hstack(*[V * e for e in evs])
            new.append(W)
    vecs = new
wv = [V[:, 0] for V in vecs if V.shape[1] == 1]
print('weight vectors:', len(wv))
def lab(v): return [sp.simplify(((O * v).T * v.conjugate())[0] / (v.T * v.conjugate())[0]) for O in ops]
labs = [lab(v) for v in wv]
for v, l in zip(wv, labs): print(l)
pair = None
for i in range(len(wv)):
    for j in range(len(wv)):
        if i != j and labs[i][1:] == labs[j][1:] and labs[i][0] != labs[j][0]:
            pair = (i, j); break
    if pair: break
x0, x1 = wv[pair[0]], wv[pair[1]]
G = [sp.simplify((x0.T * SB[M] * x1)[0]) for M in range(10)]
BV = sp.zeros(16, 16)
for mu in range(4): BV += (SB[mu] * x0) * (SB[mu] * x1).T
print('Gamma(xi0,xip) =', G, ' B_V antisym nonzero:', any(sp.simplify(z) != 0 for z in (BV - BV.T)))
mx = 0
for mu in range(4):
    for M in range(10):
        for N in range(10):
            mx = max(mx, abs(complex((x1.T * SB[mu] * (SS[M] * SB[N] - SS[N] * SB[M]) * x0)[0])))
print('max |Gamma(xi\', rho_M rho_N xi_0)_mu| =', mx)
out = {'xi0': [str(z) for z in x0], 'xip': [str(z) for z in x1]}
json.dump(out, open(os.path.join(H.OUTD, 'w2', 'S3_rank1_pair.json'), 'w'), indent=1)
print(out)
