"""Stage 10: the inverse transfer on letters, and the pairing of physical letters.

Part 1  sign conventions of the canonical holomorphic theory (stage 9):
          Q(g_k) = s1 w_k g0,  Q(g3) = s2 (w_1 g_2 - w_2 g_1),  and the same for (c, A_k, a)
Part 2  in the twisted physical complexes of stage 1 (xi0 = (1,0)):
          rho    = pi'   : physical coordinate -> holomorphic coordinate
          sigma  = iota' : holomorphic coordinate -> closed physical representative
        gamma := rho(phib), beta := rho(psi1), c := rho(c), b := rho(lam2^+)
        chain  gamma -> G_k -> g3  with the canonical signs, and  Pi(gamma, beta) := (sigma g3, sigma beta)_BV
        the same for (c, b).  Also the on-shell parts of the closed representatives.
"""
import sys, os, json
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(OUT, "..", "stage3"))
sys.path.insert(0, os.path.join(OUT, "..", "stage4"))
sys.path.insert(0, os.path.join(OUT, "..", "stage9"))
import sympy as sp
from setup3 import split_data, mode_space, wv, neg, w1, w2, v1, v2, Fr, gq, GQ
from sym import bracket

log = {}
MOM = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7))


# ------------------------------------------------------------------ Part 1
def canonical_signs():
    import wheel
    from hol import Theory
    T = Theory(1, "adjoint")
    su = wheel.Setup((Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)),
                     (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7)), T)
    h, md, N = su.h, su.h.md, su.N
    m = su.k[1]
    wk = [GQ(m[0], m[1]), GQ(m[2], m[3])]                       # w_k of stage 9
    base = md.idx[m] * md.n
    out = {}
    for tag, off in (("gauge", 0), ("matter", 4)):
        f0, f1, f2, f3 = (base + off + j for j in range(4))
        s1 = su.Qcols[f1][f0] / wk[0]
        assert su.Qcols[f2][f0] / wk[1] == s1
        s2 = su.Qcols[f3][f2] / wk[0]
        assert su.Qcols[f3][f1] / wk[1] == gq(0) - s2
        out[tag] = (s1, s2)
        S = h.S
        top = md.gen(N + off + 3, neg(m))
        out[tag + " bracket (top field, its partner)"] = repr(bracket(S, {(f3,): gq(1)}, {(top,): gq(1)}).get((), gq(0)))
    return out


# ------------------------------------------------------------------ Part 2
def solve_const(DH, rhs, nH, tag):
    """constant H-vector u with DH u = rhs identically in (w1, w2)"""
    u = sp.symbols(f"u{tag}_0:{nH}")
    expr = DH * sp.Matrix(u) - rhs
    eqs = []
    for e in expr:
        eqs += list(sp.Poly(sp.expand(e), w1, w2).coeffs()) if sp.expand(e) != 0 else []
    sol = sp.solve(eqs, u, dict=True)
    assert len(sol) == 1, (tag, sol)
    vec = sp.Matrix([sol[0].get(x, x) for x in u])
    free = vec.free_symbols - {w1, w2}
    return vec.subs({f: 0 for f in free}), len(free)


def show(vec, names):
    return {names[i]: str(sp.factor(e)) for i, e in enumerate(vec) if sp.expand(e) != 0}


def physical(name, base_letter, fibre_letter, signs, extra=()):
    d = split_data(name)
    n, names = d["n"], d["names"]
    pip, iotap, DH = d["pip"], d["iotap"], d["DH"]
    nH = DH.shape[0]
    ix = names.index
    s1, s2 = [sp.Integer(1) * (x.re.numerator) / x.re.denominator for x in signs]
    r = {}
    g0 = pip[:, ix(base_letter)]
    be = pip[:, ix(fibre_letter)]
    G1, f1 = solve_const(DH, s1 * w1 * g0, nH, "a")
    G2, f2 = solve_const(DH, s1 * w2 * g0, nH, "b")
    g3, f3 = solve_const(DH, s2 * (w1 * G2 - w2 * G1), nH, "c")
    r["undetermined parameters in the chain"] = [f1, f2, f3]
    sig = lambda u: (iotap * u).applyfunc(sp.expand)
    r[f"rho({base_letter})"] = [str(x) for x in g0]
    r[f"rho({fibre_letter})"] = [str(x) for x in be]
    r[f"sigma rho({base_letter})  (closed representative)"] = show(sig(g0), names)
    r[f"sigma rho({fibre_letter})  (closed representative)"] = show(sig(be), names)
    r["sigma(top of the chain)"] = show(sig(g3), names)
    # BV bracket on the two-mode space
    S, idx = mode_space(d, [MOM, neg(MOM)])

    def functional(u, m):
        vec = sig(u).subs(wv(m))
        return {(idx[m] * n + i,): gq(sp.nsimplify(e)) for i, e in enumerate(vec) if sp.expand(e) != 0}
    Pi = bracket(S, functional(g3, MOM), functional(be, neg(MOM))).get((), gq(0))
    r["Pi(base letter, fibre letter)"] = repr(Pi)
    for nm in extra:
        r[f"rho({nm})"] = {f"h{i}": str(sp.factor(e)) for i, e in enumerate(pip[:, ix(nm)]) if sp.expand(e) != 0}
    r["rho of the base letter as an H-vector index"] = [i for i, e in enumerate(g0) if e != 0]
    return r, d


if __name__ == "__main__":
    cs = canonical_signs()
    log["canonical signs (s1, s2)"] = {k: (repr(v[0]), repr(v[1])) if isinstance(v, tuple) else v for k, v in cs.items()}
    rc, dc = physical("chiral", "phib", "psi1", cs["matter"], extra=("phib", "psi1", "psi2", "F", "Fb", "Fb^+", "psi1^+", "phib^+"))
    rv, dv = physical("vector", "c", "lam2^+", cs["gauge"], extra=("c", "lamb1", "lamb2", "lam1", "lam2", "D", "lam2^+", "lam1^+", "c^+"))
    log["chiral"], log["vector"] = rc, rv
    for k, v in log.items():
        print(k)
        if isinstance(v, dict):
            for kk, vv_ in v.items():
                print("   ", kk, ":", vv_)
    json.dump(log, open(os.path.join(OUT, "dictionary.json"), "w"), indent=1, default=str)
