"""Finite checks on W2's ten chiral blocks. All array entries are Gaussian integers."""
from pathlib import Path
from itertools import combinations
import ast
import json
import os
import sys
import numpy as np

w = Path(__file__).resolve().parents[1]/"n4"/"engine_w2"
src = w/"src.nosync"
sys.path.insert(0, str(src))
os.chdir(src)
import w2s5_tw2 as T

def read(name):
    return json.loads((w/"out.nosync"/"w2"/name).read_text())
def matrix(x):
    x = np.asarray(x, dtype=complex)
    assert (x.real == x.real.astype(int)).all() and (x.imag == x.imag.astype(int)).all()
    assert np.max(np.abs(x)) <= 2
    return x
s, sb = map(matrix, (T.SS,T.SB))
one = np.eye(16)
assert np.array_equal(sb, s.conj())
assert np.array_equal(s,s.transpose(0,2,1))
for i in range(10):
    for j in range(10):
        assert np.array_equal(s[i]@sb[j]+s[j]@sb[i], 2*(i==j)*one)
print("10 chiral blocks, 100 Clifford products and complex conjugates: pass")
U = np.einsum("mij,mkl->ijkl", sb, sb)
F = U + U.transpose(0,2,3,1) + U.transpose(0,3,1,2)
assert not np.any(F)
assert np.any(U + U.transpose(0,2,3,1))
print("physical symmetric four-spinor tensor: zero on", F.size,"entries; two terms fail")
# A chosen chiral matrix sigma_i sigma_bar_j represents an antisymmetric rank-two product.
for i,j in combinations(range(10),2):
    J = s[i]@sb[j]
    assert np.array_equal(J@J,-one)
    def action(A, slot):
        return np.moveaxis(np.tensordot(A,J, axes=(slot,0)),-1,slot)
    # Test the three-pair identity on the nonzero invariant U, before symmetrizing.
    assert not np.any(sum(action(U,k) for k in range(4)))
    assert np.array_equal(sum(action(action(U,k),l) for k,l in combinations((1,2,3),2)), U)
    assert np.trace((2*J)@(2*J)) == -64
print("45 spin planes: paired insertions on nonzero unsymmetrized tensor and quadratic traces pass")
for r in (1,3,5,7,9):
    t = 1 + (-1)**(r*(r-1)//2)
    c = 16*(r==1) + t*(-1)**r*(10-2*r)
    print("formal rank", r, "coefficient", c)
    assert c == (16 if r==9 else 0)
tree = read("S5_tw2_tree.json")
bar = read("S5_tw2_qbar.json")
xi,eta,xb = map(lambda x:matrix(ast.literal_eval(x)), (tree['xi_w'],tree['eta_w'],bar['xibar']))
assert np.array_equal(eta,xi.conj())
assert np.array_equal(s[0] @ xi.conj(),-xb)
assert np.array_equal(np.einsum("i,mij,j->m",xi,sb[:4],xb),-16*T.NV)
print("radial spinor direction -eta, reflected direction -xibar, Gamma = -16 n")
# 4 times the vector-spinor projector, and its action on a null momentum.
for S,B in ((s,sb),(sb,s)):
    P = np.block([[4*(i==j)*one-S[i]@B[j] for j in range(4)] for i in range(4)])
    assert np.array_equal(P@P,4*P)
    assert not np.any(P@np.vstack(S[:4]))
    for n in [T.NV,T.NV.conj()]:
        X = P@np.kron(n[:,None],one)
        assert np.array_equal(X[:16,:]-n[0]*(S[0]@B[2])@X[32:48,:],4*n[0]*one)
print("both gamma-trace projections: idempotence, trace and null-wave left inverse pass")
