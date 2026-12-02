#!/usr/bin/env python3
"""Ch3-2 flag: which way does {S, z N_Phi} rescale Phi?  Exact check in a finite-dimensional BV toy with the
article's antibracket (sec2_primer eq. primer-bv-ops):
    {F, G} = d_r F/d Phi^dd  d_l G/d Phi  -  d_r F/d Phi  d_l G/d Phi^dd ,
fields: boson V (antifield V^dd odd), fermion L (antifield L^dd even), ghost c (odd, antifield c^dd even).
Toy action S = a V^2/2 + b L L' ... is replaced by the generic form S = K(V) + V^dd R_V + L^dd R_L with
K(V) = k V^2, R_V = c, R_L = m L c.  A minimal Grassmann algebra is implemented below.
Result: S + z{S, N_V} = S(V -> (1 - z)V, V^dd -> (1 + z) V^dd) + O(z^2), i.e. Phi -> (1 - hbar z)Phi, and the
kinetic counterterm of {S, z_V N_V} is -2 z_V x (kinetic term): z_V = -eps/2 gives Z_V = 1 + eps (eq:bmhv-sct-full),
a = -2 z_V (eq:bmhv-ab-general).  -> out/nphi_sign.json"""
import json
import sympy as sp
from pathlib import Path

ODD = {"Vd": True, "c": True, "L": True, "V": False, "Ld": False, "cd": False}


class G:
    """polynomial in commuting sympy coefficients times ordered monomials of named generators"""
    def __init__(self, terms=None):
        self.t = {}
        for k, v in (terms or {}).items():
            self.add(k, v)

    def add(self, mono, c):
        mono, s = canon(mono)
        if mono is None:
            return
        self.t[mono] = sp.expand(self.t.get(mono, 0) + s * c)
        if self.t[mono] == 0:
            del self.t[mono]

    def __add__(self, o):
        r = G(dict(self.t))
        for k, v in o.t.items():
            r.add(k, v)
        return r

    def __mul__(self, o):
        if not isinstance(o, G):
            return G({k: v * o for k, v in self.t.items()})
        r = G()
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                r.add(k1 + k2, v1 * v2)
        return r

    __rmul__ = __mul__


def canon(mono):
    """sort generators (odd ones anticommute); repeated odd generator -> 0"""
    m = list(mono)
    s = 1
    for i in range(len(m)):
        for j in range(len(m) - 1 - i):
            if m[j] > m[j + 1]:
                if ODD[m[j]] and ODD[m[j + 1]]:
                    s = -s
                m[j], m[j + 1] = m[j + 1], m[j]
    for a, b in zip(m, m[1:]):
        if a == b and ODD[a]:
            return None, 0
    return tuple(m), s


def gen(x):
    return G({(x,): 1})


def dl(F, x):
    """left derivative"""
    r = G()
    for mono, c in F.t.items():
        s = 1
        for i, y in enumerate(mono):
            if y == x:
                r.add(mono[:i] + mono[i + 1:], s * c)
            if ODD[y] and ODD[x]:
                s = -s
    return r


def dr(F, x):
    r = G()
    for mono, c in F.t.items():
        s = 1
        for i in range(len(mono) - 1, -1, -1):
            y = mono[i]
            if y == x:
                r.add(mono[:i] + mono[i + 1:], s * c)
            if ODD[y] and ODD[x]:
                s = -s
    return r


PAIRS = [("V", "Vd"), ("L", "Ld"), ("c", "cd")]


def bracket(F, Gf):
    r = G()
    for f, fd in PAIRS:
        r = r + dr(F, fd) * dl(Gf, f) + (dr(F, f) * dl(Gf, fd)) * (-1)
    return r


k, m, z = sp.symbols("k m z")
V, Vd, L, Ld, c, cd = (gen(x) for x in ["V", "Vd", "L", "Ld", "c", "cd"])
# a boson kinetic term needs V^2: represent V^2 by the commuting symbol via two copies is awkward; use S linear+bilinear
S = k * V * V + Vd * c + Ld * L * c * m        # Vd R_V with R_V = c ;  Ld R_L with R_L = m L c (odd)
NV = V * Vd
res = bracket(S, NV)
print("{S, N_V} =", res.t)
out = {"{S,N_V}": {" ".join(kk): str(v) for kk, v in res.t.items()}}
# compare with the rescaling V -> (1 - z) V, Vd -> (1 + z) Vd at first order in z:  k V^2 -> -2k V^2,  Vd c -> + Vd c
resc = G({("V", "V"): -2 * k, ("Vd", "c"): 1})
canon_resc = {kk: v for kk, v in G(resc.t).t.items()}
out["first-order change of S under V -> (1-z)V, V^dd -> (1+z)V^dd"] = {" ".join(kk): str(v) for kk, v in canon_resc.items()}
out["equal"] = res.t == canon_resc
print("equal to Phi -> (1 - z) Phi, Phi^dd -> (1 + z) Phi^dd :", out["equal"])
NL = L * Ld
resL = bracket(S, NL)
print("{S, N_L} =", resL.t)
# L -> (1 - z) L, Ld -> (1 + z) Ld leaves Ld L c invariant: {S, N_L} = 0 for this toy, as printed

out["{S,N_L}"] = {" ".join(kk): str(v) for kk, v in resL.t.items()}
Path(__file__).resolve().parent.joinpath("out", "nphi_sign.json").write_text(json.dumps(out, indent=1))
