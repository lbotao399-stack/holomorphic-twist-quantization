"""One loop, the dilatation line of the Gram-form identity: D_1 = D_1^adj for the TREE inner product.

definitions.md section 5: D_1 = D_1^adj + hbar [{S^(1)(Delta),-}, Gram_tree^{-1} Gram_1]. On a family of one classical Weyl weight
{S^(1)(Delta),-} is a multiple of the identity, so the commutator vanishes and D_1 must be self-adjoint for Gram_tree,
whatever Gram_1 is.  Tested on the engine's one-loop D_1 matrices (saved by engine_w2/src.nosync/w2s5_tw2.py):
   V_N = tr(d^k Z d^{N-k} Z), k = 0..N//2   (D_1: engine_w2/out.nosync/w2/S5_tw2_kern.json, 'D N<N>', columns = inputs)
   W_N = tr(d^c Z d^{N-c} psi), c = 0..N    (D_1: engine_w2/results.json, task TW25 'd1w')
with the tree Gram of tree_gram.py (planar; <d^a Z,d^a Z> = a!^2, <d^a psi,d^a psi> = 8 a!(a+1)!, common c^N dropped).
Test: Gram_tree D_1 is Hermitian.  Negative controls: the transposed D_1, and the scalar norms a!^2 used for psi.
Run from this folder: python3 d1_selfadjoint.py   (writes d1_selfadjoint.json)
"""
import os, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ENG = os.path.join(HERE, '..', 'engine_w2')
kern = json.load(open(os.path.join(ENG, 'out.nosync', 'w2', 'S5_tw2_kern.json')))
d1w = json.load(open(os.path.join(ENG, 'results.json')))['results']['TW25']['d1w']

gZ = lambda a: sp.factorial(a) ** 2
gP = lambda a: 8 * sp.factorial(a) * sp.factorial(a + 1)
gP_wrong = lambda a: 8 * sp.factorial(a) ** 2


def gram_V(N):
    V = [k for k in range(N + 1) if k <= N - k]
    return sp.Matrix(len(V), len(V), lambda i, j: gZ(V[i]) * gZ(N - V[i]) * ((V[i] == V[j]) + (V[i] == N - V[j])))


def gram_W(N, g=gP):
    return sp.diag(*[gZ(c) * g(N - c) for c in range(N + 1)])


def herm(M):
    return (M - M.conjugate().T).is_zero_matrix


out = {'V_N': {}, 'W_N': {}}
for key, cols in sorted(kern.items()):
    if not key.startswith('D N'):
        continue
    N = int(key.split('N')[1])
    D = sp.Matrix([[sp.sympify(x) for x in cols['B%d' % k]] for k in range(len(cols))]).T      # columns = inputs
    G = gram_V(N)
    out['V_N'][N] = {'D_1': str(D.tolist()), 'eigenvalues': str(D.eigenvals()), 'Gram D_1 Hermitian': herm(G * D),
                     'NEG transposed': (not herm(G * D.T)) if not herm(D) else 'D symmetric, control not informative'}
for N_s, rec in sorted(d1w.items()):
    N = int(N_s)
    D = sp.Matrix(sp.sympify(rec['D_1 on W_N']))
    G = gram_W(N)
    out['W_N'][N] = {'D_1': str(D.tolist()), 'eigenvalues': rec['eigenvalues'], 'Gram D_1 Hermitian': herm(G * D),
                     'NEG transposed': (not herm(G * D.T)) if not herm(D) else 'D symmetric, control not informative',
                     'NEG scalar norms for psi': (not herm(gram_W(N, gP_wrong) * D)) if N >= 2 else 'N < 2, not informative'}
ok = all(r['Gram D_1 Hermitian'] for fam in out.values() for r in fam.values())
neg = all(v is True for fam in out.values() for r in fam.values() for k, v in r.items() if k.startswith('NEG') and isinstance(v, bool))
out['ALL PASS'] = ok and neg
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, 'd1_selfadjoint.json'), 'w'), indent=1)
