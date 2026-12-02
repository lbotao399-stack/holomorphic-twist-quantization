#!/usr/bin/env python3
"""Check 1 (Ch3-1, item 2): the BRST breaking Delta_BRST = s_d S_d of the author's single-Majorana scheme, as an exact
three-point vertex function (c, Psi, Psi), compared with
    B_S := c^C S_C Psi-bar gammahat^m gamma5 dhat_m Psi        (S_C = (rho_C + rho_C^T)/2, the symmetric part)
    B_A := (dhat_m c^C) Psi-bar gammahat^m A_C Psi              (A_C = (rho_C - rho_C^T)/2, the antisymmetric part)
in engine conventions (nabla = d + g V rho, t = i rho, Psi-bar X Psi := Psi^T C_d X Psi, kinetic 1/2 Psi-bar dslash Psi).
Analytic expectation (derived in README): Delta_BRST = -g B_S - (g/2) B_A without the hat gluon coupling, and
Delta_BRST = -g B_S with the antisymmetric hat-gluon coupling of lem:bmhv-general(b).
The author's eq:bmhv-delta-brst contains only the B_S part (it holds as written only WITH the hat-gluon coupling).
Evaluation: exact vertex function with explicit 4d spinor components, formal hat Clifford factor (C_hat Gamma.p_hat is
antisymmetric, C_hat symmetric), numeric colour for su(3) 3, 3+3bar and adjoint, random momenta (seed 5).
"""
import itertools, json, sys
import numpy as np
import majmodel as MJ
import mmodel as MM
import rep as RP
import bmhv as B

rng = np.random.default_rng(5)
C4, G5 = MJ.C4, MJ.G5


def colour_eval(term, slotname, rho, F):
    """contract the term's colour factors; slotname: slot col -> external index letter; returns einsum over externals"""
    facs = []
    for c in term.colour:
        facs.append(c)
    # union of names
    tens, subs = [], []
    letters = {}

    def L(x):
        x = slotname.get(x, x)
        if x not in letters:
            letters[x] = chr(ord("a") + len(letters))
        return letters[x]
    for c in facs:
        if c[0] == "d":
            # delta between two names: identify by renaming later; handle with explicit identity of the right size
            tens.append(None); subs.append((c[1], c[2]))
        elif c[0] in ("r", "rA"):
            M = rho if c[0] == "r" else 0.5 * (rho - np.transpose(rho, (0, 2, 1)))
            tens.append(M); subs.append(c[2:])
        else:
            tens.append(F); subs.append(c)
    return tens, subs


def vertex(terms, rho, F, legs):
    """legs: dict with 'p' (bar momentum Psi1), 'q' (Psi2); returns {hatkey: array[a, I, i, J, j]} with hatkey in
    ('p', 'q') for (1| C_hat Gamma.phat |2) or (1|C_hat Gamma.qhat|2), and 'C' for (1|C_hat|2)."""
    na, nr = rho.shape[0], rho.shape[1]
    p, q = legs["p"], legs["q"]
    k = -p - q
    out = {}
    for T in terms:
        sl = T.slots
        ci = [i for i, s in enumerate(sl) if s.f == "c"]
        pi = [i for i, s in enumerate(sl) if s.f == "L"]
        assert len(ci) == 1 and len(pi) == 2 and len(sl) == 3, T.name
        ci = ci[0]
        for order in (pi, pi[::-1]):           # order[0] carries leg 1, order[1] leg 2
            pos = {"c": ci, 1: order[0], 2: order[1]}
            # Grassmann sign: theta_{s0} theta_{s1} theta_{s2} = sign theta_c theta_1 theta_2
            seq = [None] * 3
            seq[pos["c"]] = 0; seq[pos[1]] = 1; seq[pos[2]] = 2
            inv = sum(1 for a in range(3) for b in range(a + 1, 3) if seq[a] > seq[b])
            gs = -1 if inv % 2 else 1
            mom_of = {pos["c"]: k, pos[1]: p, pos[2]: q}
            hat_of = {pos["c"]: {"p": -1, "q": -1}, pos[1]: {"p": 1}, pos[2]: {"q": 1}}
            # tensor: axes [L slots in slot order (4 each)], then mom axes
            X = T.tensor
            nb = sum(1 for s in sl if s.axis())
            for ms in T.mom_slots:
                X = np.tensordot(X, mom_of[ms], axes=([nb], [0]))
            # X axes: the two L slots in slot order -> reorder to (leg1, leg2)
            if order[0] > order[1]:
                X = X.T
            # hat factor
            assert len(T.bilinears) == 1
            a, b, word = T.bilinears[0]
            flip = 1
            if a == order[1]:                    # bilinear written as (2| ... |1)
                flip = (-1) ** len(word)
            if word:
                assert len(word) == 1 and len(T.hat_mom) == 1 and T.hat_mom[0][1] == word[0], T.name
                hk = hat_of[T.hat_mom[0][0]]
            else:
                assert not T.hat_mom
                hk = {"C": 1}
            # colour
            names = {sl[ci].col: "a", sl[order[0]].col: "I", sl[order[1]].col: "J"}
            # resolve deltas by union-find
            uf = {}

            def find(x):
                while uf.get(x, x) != x:
                    x = uf[x]
                return x
            for c in T.colour:
                if c[0] == "d":
                    x, y = names.get(c[1], c[1]), names.get(c[2], c[2])
                    rx, ry = find(x), find(y)
                    if rx != ry:
                        if rx in ("a", "I", "J"):
                            uf[ry] = rx
                        else:
                            uf[rx] = ry
            fac, sub = [], []
            for c in T.colour:
                if c[0] == "d":
                    continue
                if c[0] in ("r", "rA"):
                    M = rho if c[0] == "r" else 0.5 * (rho - np.transpose(rho, (0, 2, 1)))
                    fac.append(M); sub.append([find(names.get(x, x)) for x in c[2:]])
                else:
                    fac.append(F); sub.append([find(names.get(x, x)) for x in c])
            allx = sorted({x for s in sub for x in s} | {"a", "I", "J"})
            lt = {x: chr(ord("a") + i) for i, x in enumerate(allx)}
            col = np.einsum(",".join("".join(lt[x] for x in s) for s in sub) + "->" + lt["a"] + lt["I"] + lt["J"], *fac)
            val = gs * flip * np.einsum("aIJ,ij->aIiJj", col, X)
            for key, cf in hk.items():
                out[key] = out.get(key, 0) + cf * val
    return out


def basis_terms():
    """B_S and B_A written as engine Terms (slots c, Psi, Psi)"""
    P = lambda c: MM.SSlot("L", c, sp="P")
    BS = [MM.term([MM.SSlot("c", "y"), P("x"), P("z")], 1j * C4, hm=[(2, "m")], bil=[(1, 2, ["m"])],
                  col=[("r", "P", "y", "x", "z")], name="BS1"),
          MM.term([MM.SSlot("c", "y"), P("x"), P("z")], 1j * C4, hm=[(2, "m")], bil=[(1, 2, ["m"])],
                  col=[("r", "P", "y", "z", "x")], name="BS2")]
    for t in BS:
        t.tensor = 0.5 * t.tensor
    BA = [MM.term([MM.SSlot("c", "y"), P("x"), P("z")], 1j * (C4 @ G5), hm=[(0, "m")], bil=[(1, 2, ["m"])],
                  col=[("rA", "P", "y", "x", "z")], name="BA")]
    return BS, BA


def fit(target, comps):
    keys = sorted(set(target) | {k for c in comps for k in c})
    A = np.array([np.concatenate([np.ravel(c.get(k, 0 * target[next(iter(target))])) for k in keys]) for c in comps]).T
    b = np.concatenate([np.ravel(target.get(k, 0 * target[next(iter(target))])) for k in keys])
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    return sol, float(np.abs(A @ sol - b).max()), float(np.abs(b).max())


def main():
    t = RP.su_basis(3)
    F = RP.structure(t)
    reps = {"su3_3": RP.rep_fund(t), "su3_3+3bar": np.array([np.block([[r, np.zeros((3, 3))], [np.zeros((3, 3)),
                                                                          -r.T]]) for r in RP.rep_fund(t)]),
            "su3_adj": RP.rep_adjoint(t)}
    BS, BA = basis_terms()
    res = {}
    for hg in (False, True):
        V = MJ.build(hat_gluon=hg, with_w=False)
        db = V["DB_terms"]
        bar = [x for x in db if not x.hat_mom and not any(w for _, _, w in x.bilinears)]
        hat = [x for x in db if x not in bar]
        for rn, rho in reps.items():
            vals = []
            for trial in range(3):
                legs = dict(p=rng.normal(size=4) + 1j * rng.normal(size=4), q=rng.normal(size=4) + 1j * rng.normal(size=4))
                vb = vertex(bar, rho, F, legs)
                vh = vertex(hat, rho, F, legs)
                vs = vertex(BS, rho, F, legs)
                va = vertex(BA, rho, F, legs)
                sol, resid, scale = fit(vh, [vs, va])
                bmax = max(float(np.abs(v).max()) for v in vb.values()) if vb else 0.0
                vals.append(dict(coef_BS=[round(sol[0].real, 12), round(sol[0].imag, 12)],
                                 coef_BA=[round(sol[1].real, 12), round(sol[1].imag, 12)],
                                 residual=resid, scale=scale, barred_part_max=bmax))
            key = f"hat_gluon={hg} {rn}"
            res[key] = vals[0] | dict(all_trials_equal=all(abs(v["coef_BS"][0] - vals[0]["coef_BS"][0]) < 1e-10 and
                                                           abs(v["coef_BA"][0] - vals[0]["coef_BA"][0]) < 1e-10 for v in vals))
            print(key, res[key], flush=True)
    json.dump(res, open("out/t1_delta_brst.json", "w"), indent=1)


if __name__ == "__main__":
    main()
