#!/usr/bin/env python3
"""Stage 26 (chiral): BMHV class of tr(e^{th1.D}X e^{th2.D}Y) against the article's general-representation kernel
(Proposition prop:allentries(1), eq. all-16-general), for every derivative pattern of total order <= N.

Conventions (engine <-> article): t_A = i rho(A), C^A_{BC} = F_{ABC}, kappa = delta; frak f = (i/2) fhat;
U_1 V_2 = (d_{+a}U)(d_+^a V) -> (i u)(i v) contracted = -eps_+(u, v); s_1 = (1/32 pi^2) int_{T_2} B, i.e.
density on R_1 (units 1/16 pi^2) = KAPPA * (-1/2) eps_+(u,v) B with KAPPA fixed once on the adjoint.
Outputs in leg variables: leg 0 (momentum b, colour C), leg 1 (momentum c, colour D); both site assignments.
Colour: tensors contracted with fixed random vectors on A, B, C, D (equality of the contractions for random vectors
is equality of the tensors with probability one; several draws are used).
Usage: python3 ccompare.py MODEL N
"""
import json, pickle, sys
from math import factorial
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import dpost as DP
import analyze as AN
import cring as CR
import rep as RP

al, be = DP.al, DP.be
b_, c_ = AN.bp, AN.cp
u, w = sp.symbols("u w")
cc = sp.symbols("cc0 cc1")           # ghost-letter variables per leg
FF = sp.symbols("F0 F1")             # frak f per leg
PB = sp.symbols("PB0 PB1")
PS = sp.symbols("PS0 PS1")
KAPPA = sp.Integer(1)


def pol_vectors(ext):
    out = []
    for j, (f, _, _) in enumerate(ext):
        if f == "L":
            lb = AN.lb0 if j == 0 else AN.lb1
            out.append({2: lb[0], 3: lb[1]})
        elif f == "V":
            Vp = AN.V0 if j == 0 else AN.V1
            out.append({mu: sum(DP.q(AN.MH[mu, a]) * Vp[a] for a in range(2)) for mu in range(4)})
        elif f.startswith("L"):
            out.append({0: DP.PSI_LEG[j]})
        else:
            out.append(None)
    return out


DP.pol_vectors = pol_vectors


def space_of_letter(kind):
    return kind.split(":")[1] if ":" in kind else "adj"


def space_of_field(code):
    if code in ("V", "L", "c", "cb"):
        return "adj"
    for p in ("Sb", "S", "Fb", "F", "L"):
        if code.startswith(p):
            return code[len(p):]
    raise ValueError(code)


def vectors(mdl, spaces, seed):
    rng = np.random.default_rng(seed)
    out = []
    for s in spaces:
        dim = mdl["F"].shape[0] if s == "adj" else mdl["reps"][s].shape[1]
        out.append(rng.normal(size=dim) + 1j * rng.normal(size=dim))
    return out


def dr_series(model, X, Y, chans, N, seed):
    mdl = RP.model(model)
    tot = 0
    for code in chans:
        data = pickle.load(open(HERE / "out" / f"{model}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}.pkl", "rb"))
        ext = data["externals"]
        spaces = [space_of_letter(X), space_of_letter(Y), space_of_field(ext[0][0]), space_of_field(ext[1][0])]
        vec = vectors(mdl, spaces, seed)
        fin = DP.taylor_fast(data, N, list(data["results"].keys()))
        for ck, e in fin.items():
            T = CR.colour_tensor(ck, mdl, list(zip(["A", "B", "C", "D"], spaces)))
            wgt = complex(np.einsum("abcd,a,b,c,d->", T, *vec))
            if abs(wgt) < 1e-12:
                continue
            subs = {}
            for leg, (f, _, _) in enumerate(ext):
                h = b_ if leg == 0 else c_
                if f == "L":
                    lb = AN.lb0 if leg == 0 else AN.lb1
                    v = u if leg == 0 else w
                    subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
            ee = sp.expand(e.subs(subs, simultaneous=True))
            for leg, (f, _, _) in enumerate(ext):
                if f == "V":
                    kappa, gauge, ok, rest = AN.gauge_to_f(ee, leg)
                    assert sp.expand(gauge) == 0 and ok and rest == 0
                    ee = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
            sub = {u: sp.I / 2 * cc[0], w: sp.I / 2 * cc[1], AN.fA: FF[0], AN.fB: FF[1],
                   DP.PSI_LEG[0]: PS[0], DP.PSI_LEG[1]: PS[1]}
            ee = sp.expand(ee.subs(sub, simultaneous=True))
            for leg, (f, _, _) in enumerate(ext):
                if f == "c":
                    ee = ee * cc[leg]
                elif f.startswith("Sb"):
                    ee = ee * PB[leg]
            tot += ee * complex(wgt)
    return sp.expand(tot)


# ------------------------------------------------------------------------------------------------ heat kernel
def hk_terms(mdl, X, Y):
    """list of (coefficient tensor over [A, B, K1, K2], letter at site 1, letter at site 2, spaces of K1, K2)"""
    F = mdl["F"]
    t = {m: 1j * rho for m, rho in mdl["reps"].items()}         # article t = i rho;  (t_C)^K_I = t[C, K, I]
    C = F                                                       # C^A_{BC} = F_{ABC}
    sx, sy = space_of_letter(X), space_of_letter(Y)
    kx, ky = X.split(":")[0], Y.split(":")[0]
    g2 = 1.0
    out = []
    if kx == "phib" and ky == "Psi":
        m = sx; tm = t[m]
        T = 1j * np.sqrt(2) * np.einsum("cki,djk->ijcd", tm, tm)                 # (t_C)^K_I (t_D)^J_K
        out.append((T, "c", "c", "adj", "adj"))
    elif kx == "Psi" and ky == "phib":
        m = sx; tm = t[m]
        T = 1j * np.sqrt(2) * np.einsum("cik,dkj->ijcd", tm, tm)                 # (t_C)^I_K (t_D)^K_J
        out.append((T, "c", "c", "adj", "adj"))
    elif kx == "phib" and ky == "f":
        m = sx; tm = t[m]
        out.append((4 * np.einsum("dli,bkl->ibdk", tm, tm), "c", "phib", "adj", m))      # (t_D)^L_I (t_B)^K_L c^D phib_K
        out.append((-4j * np.einsum("eki,ebd->ibkd", tm, C), "phib", "c", m, "adj"))       # (t_E)^K_I C^E_BD phib_K c^D
    elif kx == "f" and ky == "phib":
        m = sy; tm = t[m]
        out.append((4j * np.einsum("ead,ekj->ajdk", C, tm), "c", "phib", "adj", m))        # C^E_AD (t_E)^K_J
        out.append((-4 * np.einsum("akl,dlj->ajkd", tm, tm), "phib", "c", m, "adj"))       # (t_A)^K_L (t_D)^L_J
    elif kx == "Psi" and ky == "f":
        m = sx; tm = t[m]
        out.append((4 * np.einsum("dil,blk->ibdk", tm, tm), "c", "Psi", "adj", m))         # (t_D)^I_L (t_B)^L_K
        out.append((-4j * np.einsum("eik,ebd->ibkd", tm, C), "Psi", "c", m, "adj"))       # (t_E)^I_K C^E_BD
    elif kx == "f" and ky == "Psi":
        m = sy; tm = t[m]
        out.append((-4j * np.einsum("ead,ejk->ajdk", C, tm), "c", "Psi", "adj", m))        # C^E_AD (t_E)^J_K
        out.append((4 * np.einsum("alk,djl->ajkd", tm, tm), "Psi", "c", m, "adj"))         # (t_A)^L_K (t_D)^J_L
    elif kx == "f" and ky == "f":
        out.append((-4 * np.einsum("dae,ebf->abdf", C, C), "f", "c", "adj", "adj"))        # C^D_AE C^E_BF fhat_D c^F
        out.append((4 * np.einsum("ead,fbe->abdf", C, C), "c", "f", "adj", "adj"))         # C^E_AD C^F_BE c^D fhat_F
        for m, tm in t.items():
            out.append((-8 * np.sqrt(2) * 1j * np.einsum("amk,blm->abkl", tm, tm), "Psi", "phib", m, m))
            out.append((8 * np.sqrt(2) * 1j * np.einsum("akm,bml->abkl", tm, tm), "phib", "Psi", m, m))
    else:
        raise ValueError((X, Y))
    return out


PAR = {"c": 1, "Psi": 1, "phib": 0, "f": 0}
FIELD_OF = {"c": ("L", "c"), "phib": ("Sb",), "Psi": ("L",), "f": ("V",)}


def hk_series(model, X, Y, chans, N, seed):
    mdl = RP.model(model)
    # letter normalization of the inputs: an input frak f = (i/2) fhat
    pre_in = sp.Integer(1)
    for k in (X.split(":")[0], Y.split(":")[0]):
        if k == "f":
            pre_in *= sp.I / 2
    tot = 0
    for code in chans:
        a, bcode = code.split(".")
        ext = [a, bcode]
        spaces_ext = [space_of_field(a), space_of_field(bcode)]
        spaces = [space_of_letter(X), space_of_letter(Y)] + spaces_ext
        vec = vectors(mdl, spaces, seed)
        for T, E1, E2, s1, s2 in hk_terms(mdl, X, Y):
            for assign in ((0, 1), (1, 0)):                        # site 1 -> leg assign[0], site 2 -> leg assign[1]
                legE = {assign[0]: (E1, s1), assign[1]: (E2, s2)}
                ok = all(_field_matches(legE[l][0], ext[l]) and legE[l][1] == spaces_ext[l] for l in (0, 1))
                if not ok:
                    continue
                # colour: T over [A, B, K(site1), K(site2)] -> legs
                Tl = T if assign == (0, 1) else np.transpose(T, (0, 1, 3, 2))
                wgt = complex(np.einsum("abcd,a,b,c,d->", Tl, *vec))
                if abs(wgt) < 1e-12:
                    continue
                U = b_ if assign[0] == 0 else c_          # site-1 momentum
                Vv = c_ if assign[1] == 1 else b_
                sign = (-1) ** (PAR[E1] * PAR[E2]) if assign == (1, 0) else 1
                eps = U[0] * Vv[1] - U[1] * Vv[0]
                lett = sp.Integer(1)
                for site, E in ((assign[0], E1), (assign[1], E2)):
                    lett *= {"c": cc[site], "phib": PB[site], "Psi": PS[site], "f": -2 * sp.I * FF[site]}[E]
                dens = KAPPA * sp.Rational(-1, 2) * eps * lett * sign * pre_in
                tot += _cell(dens, U, Vv, N) * wgt
    return sp.expand(tot)


def _field_matches(E, code):
    if E == "c":
        return code in ("L", "c")
    if E == "f":
        return code == "V"
    if E == "phib":
        return code.startswith("Sb")
    if E == "Psi":
        return code.startswith("L") and code != "L"
    return False


def _cell(dens, U, Vv, N):
    y = sp.symbols("y1:4")
    Ls = [sp.I * sum(al[i] * a0 + be[i] * b0 for i, (a0, b0) in enumerate(zip(q0, q1))) for q0, q1 in
          ((U, Vv), ((0, 0), (U[0] + Vv[0], U[1] + Vv[1])), ((U[0] + Vv[0], U[1] + Vv[1]), (0, 0)))]
    tot = 0
    for k in range(N + 1):
        for m in DP.compositions(k, 3):
            num = 1
            for mi in m:
                num *= factorial(mi)
            wgt = sp.Rational(num, factorial(2 + k))
            lp = sp.Integer(1)
            for Li, mi in zip(Ls, m):
                if mi:
                    lp *= Li ** mi / factorial(mi)
            tot += wgt * lp
    return sp.expand(dens * tot)                 # int_{R_1} (plain measure, area 1/2)


def compare(model, X, Y, chans, N, seeds=(1, 2)):
    res = []
    for sd in seeds:
        dr = dr_series(model, X, Y, chans, N, sd)
        hk = hk_series(model, X, Y, chans, N, sd)
        diff = sp.expand(dr - hk)
        mx = max([abs(complex(c)) for c in sp.Poly(diff, *diff.free_symbols).coeffs()] + [0]) if diff != 0 else 0
        mdr = max([abs(complex(c)) for c in sp.Poly(dr, *dr.free_symbols).coeffs()] + [0]) if dr != 0 else 0
        res.append((mx, mdr))
    return res
