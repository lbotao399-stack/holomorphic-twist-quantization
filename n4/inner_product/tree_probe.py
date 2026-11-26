"""Tree-level probe of the radial conjugation on the scalar twist-two family (engine W2 data).

Prints: whether the engine's S-ghost eta_w on the family equals conj(xi_w) (radial conjugation xi^dagger = -conj(xi)),
and the tree constants q, s, s' of
    Q_0(xi_w) d^a Z = q d^a psi,        S_0(eta_w) d^a psi = (s + a s') d^a Z     (d = d_n, n null).
Run from this folder: python3 tree_probe.py
"""
import os, sys, json
import numpy as np
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'engine_w2', 'src.nosync')
sys.path.insert(0, SRC)
os.chdir(SRC)
import w2s5_tw2 as T

r = T.tree(log=lambda *a: None)
wv = T.weight_vectors()
xi, eta = wv['xi'], wv['eta']
xb = np.conj(xi)
c = complex(np.vdot(xb, eta) / np.vdot(xb, xb))
out = {'eta_w = c conj(xi_w)': bool(np.allclose(eta, c * xb)), 'c': str(np.round(c, 12)),
       'residual': float(np.abs(eta - c * xb).max()),
       'q': r['q'], 's': r['s'], "s'": r["s'"], '(xi,eta)': r['(xi,eta)'],
       'classical {Q,S} on V_N': r['classical relation on V_N']}
print(json.dumps(out, indent=1))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tree_probe.json'), 'w'), indent=1)
