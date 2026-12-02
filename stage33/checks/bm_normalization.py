#!/usr/bin/env python3
"""Stage 33 check: normalization of the Bochner-Martinelli kernel in the article's coordinates.

omega_BM := -x^-_a dx^{-a} / (8 pi^2 |x|^4), Omega := 2 dx^{+1} ^ dx^{+2} (article eq. z-coords).
Checks (exact, sympy): Omega ^ omega_BM is closed on C^2 minus 0, and its flux through S^3_r
(outward orientation from d^4x = dx0 dx1 dx2 dx3) is 1 for every r, with a rotation-invariant density.
"""
import json, sympy as sp
from pathlib import Path
from sympy.combinatorics import Permutation

x = sp.symbols('x0:4', real=True); I = sp.I
xpp = -(x[3] + I*x[0]); xpm = -(x[1] + I*x[2]); xmp = -(x[1] - I*x[2]); xmm = x[3] - I*x[0]

def one(f):
    return {(i,): sp.diff(f, xi) for i, xi in enumerate(x) if sp.diff(f, xi) != 0}

def wedge(a, b):
    r = {}
    for ka, ca in a.items():
        for kb, cb in b.items():
            idx = ka + kb
            if len(set(idx)) < len(idx):
                continue
            perm = sorted(range(len(idx)), key=lambda i: idx[i])
            key = tuple(sorted(idx))
            r[key] = r.get(key, 0) + Permutation(perm).signature()*ca*cb
    return r

def scal(c, a):
    return {k: c*v for k, v in a.items()}

def add(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + v
    return r

Omega = scal(2, wedge(one(xpp), one(xpm)))
r2 = sum(xi**2 for xi in x)
# lowered dotted index: x^-_{+dot} = eps_{+-} x^{--} = -x^{--},  x^-_{-dot} = eps_{-+} x^{-+} = x^{-+}
omega = scal(-1/(8*sp.pi**2*r2**2), add(scal(-xmm, one(xmp)), scal(xmp, one(xmm))))
eta = {k: sp.simplify(v) for k, v in wedge(Omega, omega).items()}
f = [0]*4
for k, v in eta.items():
    mu = [m for m in range(4) if m not in k][0]
    f[mu] += v*(-1)**mu           # eta = sum_mu f_mu iota_mu d^4x
div = sp.simplify(sum(sp.diff(f[m], x[m]) for m in range(4)))
flux_density = sp.simplify(sum(f[m]*x[m] for m in range(4)) / sp.sqrt(r2))   # f.n on |x| = r
r = sp.symbols('r', positive=True)
flux = sp.simplify(flux_density.subs(r2, r**2) * 2*sp.pi**2*r**3)
out = {"closed_away_from_origin": bool(div == 0),
       "flux_density_f_dot_n": str(flux_density),
       "total_flux_through_S3_r": str(sp.simplify(flux.subs(sp.sqrt(r2), r)))}
Path(__file__).with_suffix('.json').write_text(json.dumps(out, indent=2))
print(out)
