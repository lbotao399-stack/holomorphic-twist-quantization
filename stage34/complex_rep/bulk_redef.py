#!/usr/bin/env python3
"""Stage 34 / complex_rep: the bulk log counterterm on the bilinear is a field redefinition.

For each bulk file (cr_bulk.py, colour (u,v) on p1), solve exactly
      A_S = M G_S,      G_S = sum_f a_f N_f,      N_f = f^dd(p1) f(-p1) + f^dd(-p1) f(p1)
over the single-field counting operators N_f of the fields of the block (chiral or vector multiplet), i.e. a
rescaling of each field and the inverse rescaling of its antifield (a canonical transformation).  The solution
space is affine: the free directions are M-closed combinations (flavour rotations, symmetries of the free action).
The tensor homotopy of cr_bulk.py is not used here: its Pi is a chain projector only on holomorphic momenta, so on
the bilinear at generic momentum it reports a spurious nonzero 'class'.
Writes out/bulk_redef_NG{NG}NT{NT}_{uv}.json with G_S (free parameters set to 0) and the general solution.
Usage: python3 bulk_redef.py NG NT u v
"""
import json, sys
import sympy as sp

import cr_engine as CE
import ct_analysis as CA

E, Exact = CE.E, CE.Exact


def run(NG, NT, col):
    CE.configure(NG, NT)
    md = CE.BlockGenModes({"k1": (1, 0, 0), "k2": (1, -1, 0), "p1": (0, 1, 0)})
    S = md.S
    md.set_colour("p1", col)
    M = E.free_derivation(md, ["p1", "-p1"])
    gen = lambda m, f: md.idx[m] * CE.NP + f
    block = sorted(f for f in (CE.VECTOR if CE.is_gauge_colour(col) else CE.CHIRAL) if f < CE.NF_FIELDS)

    def counting(f):
        G = {}
        for a, b in (("p1", "-p1"), ("-p1", "p1")):
            G = S.add(G, S.mul({(gen(a, f + CE.NF_FIELDS),): Exact.const(1)}, {(gen(b, f),): Exact.const(1)}))
        return G
    Ns = [counting(f) for f in block]
    MNs = [S.clean(M(N)) for N in Ns]
    d = json.load(open(CE.OUT / f"bulk_NG{NG}NT{NT}_{col[0]}{col[1]}.json"))
    A = CA.parse(md, d["G_log(L/eps)_coefficient_A"])
    a = sp.symbols(f"a0:{len(block)}")
    eqs = []
    for k in set(A) | {k for m in MNs for k in m}:
        e = sp.expand(sum(a[i] * MNs[i].get(k, Exact()).sym() for i in range(len(block))) - A.get(k, Exact()).sym())
        if e != 0:
            eqs += sp.Poly(e, *E.BSYM).coeffs()
    sol = sp.solve(eqs, a, dict=True)
    res = {"NG": NG, "NT": NT, "colour p1": list(col), "fields": [CE.NAMES[f] for f in block]}
    if not sol:
        res["A_S = M G_S solvable with single-field rescalings"] = False
    else:
        s = sol[0]
        free = [x for x in a if x not in s]
        res["A_S = M G_S solvable with single-field rescalings"] = True
        res["general solution a_f"] = {CE.NAMES[block[i]]: str(s.get(a[i], a[i])) for i in range(len(block))}
        res["free parameters (M-closed directions)"] = [str(x) for x in free]
        vals = {x: 0 for x in free}
        G = {}
        for i, N in enumerate(Ns):
            c = sp.expand(sp.sympify(s.get(a[i], a[i])).subs(vals))
            if c != 0:
                G = S.add(G, S.scale(Exact.const(c), N))
        res["G_S (free parameters 0)"] = CE.show(md, G)
        res["check M G_S = A_S"] = not S.clean(S.sub(M(G), A))
        # symmetric (hermitian) split for the chiral block: equal rescaling of phi and phibar fixes the
        # flavour-rotation freedom N_phibar - N_phi (a symmetry of the free action)
        if not CE.is_gauge_colour(col) and free:
            i_phi, i_bar = block.index(12), block.index(16)
            eq = sp.expand(sp.sympify(s.get(a[i_phi], a[i_phi])) - sp.sympify(s.get(a[i_bar], a[i_bar])))
            fs = sp.solve(eq, free[0], dict=True)
            if fs:
                vals = {x: 0 for x in free}
                vals.update(fs[0])
                Gs = {}
                for i, N in enumerate(Ns):
                    c = sp.expand(sp.sympify(s.get(a[i], a[i])).subs(vals))
                    if c != 0:
                        Gs = S.add(Gs, S.scale(Exact.const(c), N))
                res["symmetric split"] = {str(k): str(v) for k, v in vals.items()}
                res["G_S (symmetric split)"] = CE.show(md, Gs)
                res["check M G_S(symmetric) = A_S"] = not S.clean(S.sub(M(Gs), A))
    CE.dump(CE.OUT / f"bulk_redef_NG{NG}NT{NT}_{col[0]}{col[1]}.json", res)
    print(col, json.dumps({k: v for k, v in res.items() if k != "G_S (free parameters 0)"}))
    return res


if __name__ == "__main__":
    NG, NT, u, v = map(int, sys.argv[1:5])
    run(NG, NT, (u, v))
