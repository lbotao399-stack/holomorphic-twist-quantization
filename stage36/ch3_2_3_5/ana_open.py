#!/usr/bin/env python3
"""Ch3-2 (1): open-index pair frak f_A frak f_B (= -1/4 fhat_A fhat_B) at g^2 and g^3, read off shell.
Basis (engine language, lib36 dictionary): Lorentz structures
   T1 = (nabla_{+a} f)^x lambdabar^{a y},  T2 = f^x E^y,  T3 = V_{+a}^x (nabla_+^a E)^y
times the five open-colour tensors c1..c5 of ops36.COL2 (x on the first factor, y on the second); at g^3 also
   W  = (V_{+a}^x lambdabar^{a y}) f^z  and  T4 = [V_{+a}, V_+^a]^x E^y  with colour tensors.
Article eq:bmhv-ff:  s_1(fhat_A fhat_B)|_{g^2,pair} = (g^2/8pi^2)(c4 - c5) T1  (mod s_0), i.e. engine value -1/2 (c4 - c5) T1.
-> out/open_fit.json"""
import json, sys, warnings
import numpy as np, sympy as sp
import lib36 as L, ops36 as O
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "ff_offshell.json"))
ext2 = [("L", 0, "C"), ("V", 1, "D")]
ext3 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]

def lorentz():
    T1 = lambda col: O.eps_pair(lambda a: O.nabla(O.fN(), "+", a), lambda b: O.lbN(b), col)
    T2 = lambda col: O.pair(O.fN(), O.Elam(), col)
    T3 = lambda col: O.eps_pair(lambda a: O.Vp(a), lambda b: O.nabla(O.Elam(), "+", b), col)
    return [("T1", T1), ("T2", T2), ("T3", T3)]

def basis2():
    out = []
    for ln, lf in lorentz():
        for cn, cf in O.COL2():
            out.append((ln + "[" + cn + "]", lf(cf)))
    return out

def total(ch):
    tot = {}
    fams = {}
    for lab, ent in d[ch].items():
        cd = L.to_cdict(ent)
        tot = L.add_cdict(tot, cd)
    return tot

def show(names, r):
    return {n: str(L.qround(x)) for n, x in zip(names, r) if abs(x) > 1e-9}

if __name__ == "__main__":
    out = {}
    b2 = basis2()
    syms2 = L.syms_for(ext2)
    tot2 = total("g2_LV")
    mes2 = [O.me(op, ext2) for _, op in b2]
    r, mx, nr, ny = L.fit(tot2, mes2, ["A", "B", "C", "D"], syms2)
    out["g2_total"] = dict(coeffs=show([n for n, _ in b2], r), resid=mx, norm=ny)
    print("g2 open total:", out["g2_total"])
    json.dump(out, open(L.OUT / "open_fit.json", "w"), indent=1)


def VV():
    """[V_{+a}, V_+^a]^lab = sum eps^{ab} [V_a, V_b]"""
    def f(lab):
        out = []
        for (a, b), e in O.EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in O.bracket(O.Vp(a), O.Vp(b))(lab)]
        return out
    return f


def Vlb():
    """[V_{+a}, lambdabar^a]^lab"""
    def f(lab):
        out = []
        for (a, b), e in O.EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in O.bracket(O.Vp(a), O.lbN(b))(lab)]
        return out
    return f


def basis3():
    out = list(basis2())
    for cn, cf in O.COL2():
        out.append(("W[" + cn + "]", O.pair(Vlb(), O.fN(), cf)))
    for cn, cf in O.COL2():
        out.append(("T4[" + cn + "]", O.pair(VV(), O.Elam(), cf)))
    return out


def run3():
    b3 = basis3()
    syms3 = L.syms_for(ext3)
    tot3 = total("g3_LVV")
    mes3 = [O.me(op, ext3) for _, op in b3]
    names = [n for n, _ in b3]
    free = ["A", "B", "C", "D", "E"]
    r, mx, nr, ny = L.fit(tot3, mes3, free, syms3, nsample=600)
    res = dict(coeffs=show(names, r), resid=mx, norm=ny)
    # covariant completion prediction from the g^2 coefficients: same 15 coefficients
    return res, (b3, mes3, names, free, syms3, tot3)


if __name__ == "__main__" and "g3" in sys.argv:
    res, _ = run3()
    print("g3 open total:", res)
    o = json.load(open(L.OUT / "open_fit.json")); o["g3_total"] = res
    json.dump(o, open(L.OUT / "open_fit.json", "w"), indent=1)
