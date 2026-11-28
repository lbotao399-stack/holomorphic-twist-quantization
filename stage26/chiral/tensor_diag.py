"""Full colour tensors of DR and of the article's formula for one family at derivative order 0: the coefficient of a
fixed kinematic monomial, as a tensor over [A, B, C, D]; planar/non-planar decomposition for gl(N)."""
import sys, pickle
sys.path.insert(0, ".."); sys.path.insert(0, "../../stage25")
import numpy as np, sympy as sp
import ccompare as CC, cring as CR, rep as RP, dpost as DP, analyze as AN

def dr_tensor(model, X, Y, code, mono):
    mdl = RP.model(model)
    data = pickle.load(open(f"out/{model}_{X.replace(':','-')}_{Y.replace(':','-')}_{code}.pkl", "rb"))
    ext = data["externals"]
    spaces = [CC.space_of_letter(X), CC.space_of_letter(Y), CC.space_of_field(ext[0][0]), CC.space_of_field(ext[1][0])]
    fin = DP.taylor_fast(data, 0, list(data["results"].keys()))
    T = 0
    for ck, e in fin.items():
        subs = {}
        for leg, (f, _, _) in enumerate(ext):
            h = AN.bp if leg == 0 else AN.cp
            if f == "L":
                lb = AN.lb0 if leg == 0 else AN.lb1
                v = CC.u if leg == 0 else CC.w
                subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
        ee = sp.expand(e.subs(subs, simultaneous=True))
        ee = sp.expand(ee.subs({CC.u: sp.I / 2 * CC.cc[0], CC.w: sp.I / 2 * CC.cc[1]}, simultaneous=True))
        for leg, (f, _, _) in enumerate(ext):
            if f.startswith("Sb"):
                ee = ee * CC.PB[leg]
        coef = complex(sp.Poly(ee, *sorted(ee.free_symbols, key=str)).coeff_monomial(mono)) if ee != 0 else 0
        if coef == 0:
            continue
        T = T + coef * CR.colour_tensor(ck, mdl, list(zip("ABCD", spaces)))
    return T

def hk_tensor(model, X, Y, code, mono):
    mdl = RP.model(model)
    a, b = code.split(".")
    ext = [a, b]
    spaces_ext = [CC.space_of_field(a), CC.space_of_field(b)]
    pre_in = 1
    for k in (X.split(":")[0], Y.split(":")[0]):
        if k == "f": pre_in *= 0.5j
    T = 0
    for Tt, E1, E2, s1, s2 in CC.hk_terms(mdl, X, Y):
        for assign in ((0, 1), (1, 0)):
            legE = {assign[0]: (E1, s1), assign[1]: (E2, s2)}
            if not all(CC._field_matches(legE[l][0], ext[l]) and legE[l][1] == spaces_ext[l] for l in (0, 1)):
                continue
            Tl = Tt if assign == (0, 1) else np.transpose(Tt, (0, 1, 3, 2))
            U = CC.b_ if assign[0] == 0 else CC.c_
            Vv = CC.c_ if assign[1] == 1 else CC.b_
            sign = (-1) ** (CC.PAR[E1] * CC.PAR[E2]) if assign == (1, 0) else 1
            eps = U[0] * Vv[1] - U[1] * Vv[0]
            lett = 1
            for site, E in ((assign[0], E1), (assign[1], E2)):
                lett *= {"c": CC.cc[site], "phib": CC.PB[site], "Psi": CC.PS[site], "f": -2 * sp.I * CC.FF[site]}[E]
            dens = sp.expand(sp.Rational(-1, 2) * eps * lett * sign * pre_in / 2)        # int_{R_1} 1 = 1/2
            coef = complex(sp.Poly(dens, *sorted(dens.free_symbols, key=str)).coeff_monomial(mono)) if dens != 0 else 0
            T = T + coef * Tl
    return T

if __name__ == "__main__":
    model, X, Y, code, mono = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sp.sympify(sys.argv[5])
    D = dr_tensor(model, X, Y, code, mono)
    H = hk_tensor(model, X, Y, code, mono)
    print("|DR| %.4f  |HK| %.4f  |DR-HK| %.4f" % (np.abs(D).max(), np.abs(H).max(), np.abs(D - H).max()))
    mdl = RP.model(model)
    t = mdl["t"]
    if mdl["F"].shape[0] == t.shape[1] ** 2:       # gl(N): project the difference onto planar/trace structures
        N = t.shape[1]
        def proj(T):
            M = np.einsum("abcd,aij,bjk->cdik", T, t, t)
            basis = [np.einsum("cij,djk->cdik", t, t), np.einsum("dij,cjk->cdik", t, t),
                     np.einsum("cd,ik->cdik", np.einsum("cij,dji->cd", t, t), np.eye(N)),
                     np.einsum("c,dik->cdik", np.einsum("cii->c", t), t), np.einsum("cik,d->cdik", t, np.einsum("cii->c", t)),
                     np.einsum("c,d,ik->cdik", np.einsum("cii->c", t), np.einsum("cii->c", t), np.eye(N))]
            Bm = np.array([b.reshape(-1) for b in basis]).T
            sol, res, *_ = np.linalg.lstsq(Bm, M.reshape(-1), rcond=None)
            return np.round(sol, 6), float(np.abs(Bm @ sol - M.reshape(-1)).max())
        print("DR  [tCtD, tDtC, tr(tCtD)1, tr(tC)tD, tC tr(tD), trtr1], resid:", proj(D))
        print("HK  same basis:", proj(H))
