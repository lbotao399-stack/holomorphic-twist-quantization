"""The N = 0 supercharge line of the Gram-form identity, from the engine's one-loop data: the target for Gram_1.

V_0 = tr ZZ, W_0 = tr Z psi; Gram_tree = (2, 8) (tree_gram.py); s = -16, q = 2 (tree_probe.json).
Q_1 V_0 = (KQ - c_xi * 2q) W_0,  S_1 W_0 = (KS - c_eta s) V_0  (two-body kernels KQ, KS from
engine_w2/out.nosync/w2/S5_tw2_kern.json; one-body terms as in engine_w2/src.nosync/w2s5_tw2.py), with
c_xi = th^xi + L - 79/12, c_eta = th^eta - 3L + 3/2.
Identity (definitions section 5, X = xi_w, X^dagger = -eta_w):  S_1 = -Q_1^adj + s (m_W - m_V).
Prints: the {Q,S} relation at N = 0 (must vanish with th^xi + th^eta = 77/12 + 2L) and m_W - m_V solved with th^eta = conj(th^xi).
Run from this folder: python3 gram1_target.py
"""
import os, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
kern = json.load(open(os.path.join(HERE, '..', 'engine_w2', 'out.nosync', 'w2', 'S5_tw2_kern.json')))
L = sp.Symbol('L', real=True)           # log(3/2)
log2, log3 = sp.symbols('log2 log3')
to_L = lambda e: sp.expand(sp.sympify(e).subs(log3, log2 + L))
KQ = to_L(kern['Q N0']['B0'][0]); KS = to_L(kern['S N0']['M0'][0])
q, s = 2, -16
tx_r, tx_i = sp.symbols('thxi_re thxi_im', real=True)
thx = tx_r + sp.I * tx_i
the = sp.Symbol('theta_eta')
c_xi = thx + L - sp.Rational(79, 12)
c_eta = the - 3 * L + sp.Rational(3, 2)
a = sp.expand(KQ - c_xi * 2 * q)          # Q_1 V_0 = a W_0
b = sp.expand(KS - c_eta * s)             # S_1 W_0 = b V_0
QS = sp.expand(s * a + b * 2 * q)         # S_0 Q_1 V_0 + S_1 Q_0 V_0 (coefficient of V_0)
QS_on_rel = sp.simplify(QS.subs(the, sp.Rational(77, 12) + 2 * L - thx))
dm = sp.Symbol('dm')
adj = sp.conjugate(a) * sp.Rational(8, 2)
sol = sp.solve(sp.Eq(b.subs(the, sp.conjugate(thx)), -adj + s * dm), dm)[0]
out = {'KQ (two-body Q_1 on V_0)': str(KQ), 'KS (two-body S_1 on W_0)': str(KS),
       'Q_1 V_0 coefficient': str(a), 'S_1 W_0 coefficient': str(b),
       '{Q,S} on V_0 with th^xi + th^eta = 77/12 + 2L (must be 0 = D_1)': str(QS_on_rel),
       'm_W - m_V (th^eta = conj th^xi)': str(sp.simplify(sol))}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(HERE, 'gram1_target.json'), 'w'), indent=1)
