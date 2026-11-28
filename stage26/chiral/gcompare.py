#!/usr/bin/env python3
"""Stage 26 (chiral): the comparison for a general gauge algebra g and general representation R, symbolically.

The engine's colour factor of every graph is a universal tensor network of structure constants F_{abc} and
representation matrices rho(a)_{IJ} (nabla = d + g V rho; [rho(a), rho(b)] = F_{cab} rho(c)).  The two-site class of
s_1 on tr(e^{th1.D}X e^{th2.D}Y) is therefore a sum  sum_n K_n(kinematics) N_n  over networks N_n.  Both sides
(DR, and the article's general kernel with t = i rho, C^A_{BC} = F_{ABC}) are reduced to a basis with the only
universal relations, the representation property and the Jacobi identity, and the kinematic coefficient of every
basis network is compared exactly (all derivative orders, exact simplex integrals).  No group is chosen.
Usage: python3 gcompare.py SOURCE_MODEL           (SOURCE_MODEL only names the pickles; colour stays symbolic)
"""
import itertools, json, pickle, sys
from collections import defaultdict
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import dpost as DP
import analyze as AN
import exact as EX
import ccompare as CC

FIXED = ("A", "B", "C", "D")


# ------------------------------------------------------------------------------------------------ networks
def canon(factors):
    """factors: ('F', a, b, c) | ('r', m, a, I, J) | ('d', x, y); every name not in FIXED is a dummy.
    Returns (sign, key) with deltas resolved, F sorted with its sign, dummies renamed canonically; None if zero."""
    uf = {}

    def find(x):
        while uf.get(x, x) != x:
            x = uf[x]
        return x
    Fs = [f[1:] for f in factors if f[0] == "F"]
    Rs = [f for f in factors if f[0] == "r"]
    Ys = [f for f in factors if f[0] in ("Y", "Yb")]
    ds = [f[1:] for f in factors if f[0] == "d"]
    isd = lambda x: x not in FIXED
    for a, b in ds:
        ra, rb = find(a), find(b)
        if ra == rb:
            continue
        if isd(ra):
            uf[ra] = rb
        else:
            uf[rb] = ra
    names = {x for f in Fs for x in f} | {x for r in Rs for x in r[2:]} | {x for d in ds for x in d} | \
        {x for y in Ys for x in y[1:]}
    cls = defaultdict(list)
    for x in names:
        cls[find(x)].append(x)
    rep, dpairs = {}, []
    for r, xs in cls.items():
        fixed = sorted(x for x in xs if not isd(x))
        rp = fixed[0] if fixed else r
        for x in xs:
            rep[x] = rp
        for y in fixed[1:]:
            dpairs.append((fixed[0], y))
    Fs = [tuple(rep.get(x, x) for x in f) for f in Fs]
    Rs = [r[:2] + tuple(rep.get(x, x) for x in r[2:]) for r in Rs]
    Ys = [(y[0],) + tuple(rep.get(x, x) for x in y[1:]) for y in Ys]
    for f in Fs:
        if len(set(f)) < 3:
            return None
    dummies = sorted({x for f in Fs for x in f if isd(x)} | {x for r in Rs for x in r[2:] if isd(x)} |
                     {x for y in Ys for x in y[1:] if isd(x)})
    best = None
    for pm in itertools.permutations(range(len(dummies))):
        mp = {d: f"x{pm[i]}" for i, d in enumerate(dummies)}
        sgn, o2 = 1, []
        for f in Fs:
            g_ = tuple(mp.get(x, x) for x in f)
            perm = sorted(range(3), key=lambda i: g_[i])
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
            sgn *= -1 if inv % 2 else 1
            o2.append(("F",) + tuple(g_[i] for i in perm))
        for r in Rs:
            o2.append(r[:2] + tuple(mp.get(x, x) for x in r[2:]))
        for y in Ys:
            o2.append((y[0],) + tuple(sorted(mp.get(x, x) for x in y[1:])))
        o2 = tuple(sorted(o2, key=str))
        if best is None or str(o2) < str(best[1]):
            best = (sgn, o2)
    return best[0], (best[1], tuple(sorted(dpairs)))


def from_engine_key(ck):
    """engine key -> list of (coefficient, factor list); rho_A(a)_{IJ} = (rho(a)_{IJ} - rho(a)_{JI})/2 (an index swap,
    i.e. a non-covariant contraction for a complex representation)"""
    facs, dps = ck
    terms = [(sp.Integer(1), [])]
    for f in facs:
        if f[0] in ("r", "Y", "Yb"):
            terms = [(c, l + [f]) for c, l in terms]
        elif f[0] == "rA":
            m, a, I, J = f[1:]
            terms = [(c * sp.Rational(1, 2), l + [("r", m, a, I, J)]) for c, l in terms] + \
                    [(-c * sp.Rational(1, 2), l + [("r", m, a, J, I)]) for c, l in terms]
        else:
            terms = [(c, l + [("F",) + tuple(f)]) for c, l in terms]
    return [(c, l + [("d",) + tuple(p) for p in dps]) for c, l in terms]


def reduce(sign, key, depth=0):
    """rewrite in the basis: products rho(X)rho(Y) along a matter line with free adjoint X < Y; F rho; F F with the
    (A B | C D) channel eliminated by Jacobi.  Returns {basis key: coefficient}."""
    facs, dps = key
    Rs = [f for f in facs if f[0] == "r"]
    Fs = [f for f in facs if f[0] == "F"]
    # rule 1: rho(X)_{I k} rho(Y)_{k J} with free X > Y  ->  rho(Y) rho(X) + F_{cXY} rho(c)
    for r1, r2 in itertools.permutations(Rs, 2):
        if r1[1] == r2[1] and r1[4] == r2[3] and r1[4] not in FIXED and r1[2] in FIXED and r2[2] in FIXED and r1[2] > r2[2]:
            others = [f for f in facs if f is not r1 and f is not r2]
            m, X, Y, I, k, J = r1[1], r1[2], r2[2], r1[3], r1[4], r2[4]
            t1 = others + [("r", m, Y, I, k), ("r", m, X, k, J)]
            t2 = others + [("F", "_c", X, Y), ("r", m, "_c", I, J)]
            out = defaultdict(int)
            for t in (t1, t2):
                c = canon(list(t) + [("d",) + p for p in dps])
                if c is None:
                    continue
                for kk, v in reduce(*c, depth + 1).items():
                    out[kk] += sign * v
            return dict(out)
    # rule 3: invariance of Wbar (rho row free, column on Wbar) and of W (rho column free, row on W):
    #   rho(a)_{R m} Wb(P, Q, m) = - rho(a)_{P m} Wb(R, Q, m) - rho(a)_{Q m} Wb(P, R, m),  eliminated when R = max
    #   rho(a)_{m R} Y(P, Q, m)  = - rho(a)_{m P} Y(R, Q, m)  - rho(a)_{m Q} Y(P, R, m),   eliminated when R = max
    for yv in [f for f in facs if f[0] in ("Y", "Yb")]:
        for r in Rs:
            row_free = yv[0] == "Yb"
            mm = r[4] if row_free else r[3]
            R = r[3] if row_free else r[4]
            if mm not in yv[1:] or mm in FIXED or R not in FIXED:
                continue
            PQ = list(yv[1:]); PQ.remove(mm)
            if not all(x in FIXED for x in PQ) or R != max(PQ + [R]):
                continue
            others = [f for f in facs if f is not yv and f is not r]
            out = defaultdict(int)
            for k in range(2):
                P_ = PQ[k]; rest = PQ[1 - k]
                rr = ("r", r[1], r[2], P_, "_m") if row_free else ("r", r[1], r[2], "_m", P_)
                t = others + [rr, (yv[0], R, rest, "_m")]
                c = canon(list(t) + [("d",) + p for p in dps])
                if c is None:
                    continue
                for kk, v in reduce(*c, depth + 1).items():
                    out[kk] += -sign * v
            return dict(out)
    # rule 2: Jacobi on F_{PQx} F_{xRS} with free P, Q, R, S = {A, B, C, D}: eliminate the channel pairing A with B
    if len(Fs) == 2 and not Rs:
        f1, f2 = Fs
        sh = set(f1[1:]) & set(f2[1:])
        if len(sh) == 1:
            x = sh.pop()
            p1 = [y for y in f1[1:] if y != x]
            p2 = [y for y in f2[1:] if y != x]
            if set(p1 + p2) == set(FIXED) and ({"A", "B"} == set(p1) or {"A", "B"} == set(p2)):
                # F_{ABx}F_{xCD} = -F_{ACx}F_{xDB} - F_{ADx}F_{xBC}   (Jacobi; checked numerically in check_rules)
                s0, k0 = canon([("F", "A", "B", "_x"), ("F", "_x", "C", "D")])
                s_this, _ = canon(list(facs) + [("d",) + p for p in dps])
                pref = sign * s_this * s0          # this network = pref * (F_{ABx}F_{xCD}) in canonical sign
                out = defaultdict(int)
                for t in ([("F", "A", "C", "_x"), ("F", "_x", "D", "B")], [("F", "A", "D", "_x"), ("F", "_x", "B", "C")]):
                    c = canon(t)
                    out[c[1]] += -pref * c[0]
                return dict(out)
    return {key: sign}


def check_rules():
    """numerical check of the two relations on su(3) with the fundamental and the adjoint"""
    import numpy as np, rep as RP
    t = RP.su_basis(3); F = RP.structure(t)
    for rho in (RP.rep_fund(t), RP.rep_adjoint(t)):
        lhs = np.einsum("xik,ykj->xyij", rho, rho)
        rhs = np.einsum("yik,xkj->xyij", rho, rho) + np.einsum("cxy,cij->xyij", F, rho)
        assert np.abs(lhs - rhs).max() < 1e-12
    j = (np.einsum("abx,xcd->abcd", F, F) + np.einsum("acx,xdb->abcd", F, F) + np.einsum("adx,xbc->abcd", F, F))
    assert np.abs(j).max() < 1e-12
    return True


# ------------------------------------------------------------------------------------------------ the two sides
def dr_side(model, X, Y, chans):
    acc, one = defaultdict(dict), []
    for code in chans:
        data = pickle.load(open(HERE / "out" / f"{model}_{X.replace(':', '-')}_{Y.replace(':', '-')}_{code}.pkl", "rb"))
        ext = data["externals"]
        pre = DP.prefactors(data, list(data["results"].keys()))
        for (ck, sig), P in pre.items():
            if P == 0:
                continue
            if ck[1] and any(set(p) & {"A", "B"} for p in ck[1]):
                one.append((code, str(ck)))
                continue
            Ls = DP.nodes(sig)
            n = sig[0]
            e = _onshell(P, ext)
            integ = EX.integrate_simplex(e, DP.xs[:n], Ls)
            for c0, facl in from_engine_key(ck):
                c = canon(facl)
                if c is None:
                    continue
                for bk, coef in reduce(*c).items():
                    EX.add_into(acc[bk], integ, c0 * coef)
    return acc, one


def _onshell(P, ext):
    subs = {}
    for leg, (f, _, _) in enumerate(ext):
        h = AN.bp if leg == 0 else AN.cp
        if f == "L":
            lb = AN.lb0 if leg == 0 else AN.lb1
            v = CC.u if leg == 0 else CC.w
            subs.update({lb[0]: v * h[0], lb[1]: v * h[1]})
    e = sp.expand(P.subs(subs, simultaneous=True))
    for leg, (f, _, _) in enumerate(ext):
        if f == "V":
            kappa, gauge, ok, rest = AN.gauge_to_f(e, leg)
            assert sp.expand(gauge) == 0 and ok and rest == 0
            e = sp.expand(kappa * (AN.fA if leg == 0 else AN.fB))
    e = sp.expand(e.subs({CC.u: sp.I / 2 * CC.cc[0], CC.w: sp.I / 2 * CC.cc[1], AN.fA: CC.FF[0], AN.fB: CC.FF[1],
                          DP.PSI_LEG[0]: CC.PS[0], DP.PSI_LEG[1]: CC.PS[1]}, simultaneous=True))
    for leg, (f, _, _) in enumerate(ext):
        if f == "c":
            e = e * CC.cc[leg]
        elif f.startswith("Sb"):
            e = e * CC.PB[leg]
    return sp.expand(e)


# The engine's vertices are -1 x the manuscript's Feynman rules (Section 3) term by term (gauge Yukawas:
# engine -sqrt2 g rho psibar.lambdabar phi vs manuscript -i sqrt2 g t psibar.lambdabar phi = +sqrt2 g rho ...), while
# its Wbar Yukawa -1/2 Yb psibar.psibar phibar has the manuscript's form -1/2 d d Wbar psibar.psibar phibar.  With one
# overall convention the manuscript's tensor is therefore Wbar^{IJK} = -Yb^{IJK} (engine tensor 'Yb').
WB_SIGN = -1


def hk_networks(X, Y):
    """the article's kernel as (coefficient, factor list over A, B, K1, K2, letter at site 1, letter at site 2);
    t = i rho: (t_C)^K_I = i rho(C)_{KI};  C^A_{BC} = F_{ABC}"""
    kx, ky = X.split(":")[0], Y.split(":")[0]
    m = X.split(":")[1] if ":" in X else (Y.split(":")[1] if ":" in Y else None)
    I_ = sp.I
    r = lambda a, i, j: ("r", m, a, i, j)
    F = lambda a, b, c: ("F", a, b, c)
    T = []
    if (kx, ky) == ("phib", "Psi"):      # i sqrt2 (t_C)^K_I (t_D)^J_K c^C c^D ;  I = A, J = B
        T.append((I_ * sp.sqrt(2) * I_ * I_, [r("K1", "_k", "A"), r("K2", "B", "_k")], "c", "c"))
    elif (kx, ky) == ("Psi", "phib"):    # i sqrt2 (t_C)^I_K (t_D)^K_J
        T.append((I_ * sp.sqrt(2) * I_ * I_, [r("K1", "A", "_k"), r("K2", "_k", "B")], "c", "c"))
    elif (kx, ky) == ("phib", "f"):      # 4 (t_D)^L_I (t_B)^K_L c^D phib_K  - 4i (t_E)^K_I C^E_BD phib_K c^D
        T.append((4 * I_ * I_, [r("K1", "_l", "A"), r("B", "K2", "_l")], "c", "phib"))
        T.append((-4 * I_ * I_, [r("_e", "K1", "A"), F("_e", "B", "K2")], "phib", "c"))
    elif (kx, ky) == ("f", "phib"):      # 4i C^E_AD (t_E)^K_J c^D phib_K  - 4 (t_A)^K_L (t_D)^L_J phib_K c^D
        T.append((4 * I_ * I_, [F("_e", "A", "K1"), r("_e", "K2", "B")], "c", "phib"))
        T.append((-4 * I_ * I_, [r("A", "K1", "_l"), r("K2", "_l", "B")], "phib", "c"))
    elif (kx, ky) == ("Psi", "f"):       # 4 (t_D)^I_L (t_B)^L_K c^D Psi^K  - 4i (t_E)^I_K C^E_BD Psi^K c^D
        T.append((4 * I_ * I_, [r("K1", "A", "_l"), r("B", "_l", "K2")], "c", "Psi"))
        T.append((-4 * I_ * I_, [r("_e", "A", "K1"), F("_e", "B", "K2")], "Psi", "c"))
        # - 4 sqrt2 Wb^{IKM} (t_B)^L_M phib_K phib_L
        T.append((WB_SIGN * -4 * sp.sqrt(2) * I_, [("Yb", "A", "K1", "_m"), r("B", "K2", "_m")], "phib", "phib"))
    elif (kx, ky) == ("f", "Psi"):       # -4i C^E_AD (t_E)^J_K c^D Psi^K  + 4 (t_A)^L_K (t_D)^J_L Psi^K c^D
        T.append((-4 * I_ * I_, [F("_e", "A", "K1"), r("_e", "B", "K2")], "c", "Psi"))
        T.append((4 * I_ * I_, [r("A", "_l", "K1"), r("K2", "B", "_l")], "Psi", "c"))
        # + 4 sqrt2 (t_A)^K_M Wb^{MJL} phib_K phib_L
        T.append((WB_SIGN * 4 * sp.sqrt(2) * I_, [r("A", "K1", "_m"), ("Yb", "_m", "B", "K2")], "phib", "phib"))
    elif (kx, ky) in (("c", "c"), ("c", "phib"), ("phib", "c"), ("c", "Psi"), ("Psi", "c"), ("phib", "phib")):
        pass                             # the six vanishing pairs of eq. (all-16-general)
    elif (kx, ky) == ("c", "f"):         # 4 C^A_{FC} C^F_{BE} c^C_1 c^E_2
        T.append((4, [F("A", "_f", "K1"), F("_f", "B", "K2")], "c", "c"))
    elif (kx, ky) == ("f", "c"):         # 4 C^F_{AC} C^B_{FE} c^C_1 c^E_2
        T.append((4, [F("_f", "A", "K1"), F("B", "_f", "K2")], "c", "c"))
    elif (kx, ky) == ("Psi", "Psi"):     # -2i (t_E)^I_M Wb^{MJK} c^E phib_K  - 2i Wb^{IKM} (t_E)^J_M phib_K c^E
        T.append((WB_SIGN * -2 * I_ * I_, [r("K1", "A", "_m"), ("Yb", "_m", "B", "K2")], "c", "phib"))
        T.append((WB_SIGN * -2 * I_ * I_, [("Yb", "A", "K1", "_m"), r("K2", "B", "_m")], "phib", "c"))
    elif (kx, ky) == ("f", "f"):
        T.append((-4, [F("K1", "A", "_e"), F("_e", "B", "K2")], "f", "c"))
        T.append((4, [F("_e", "A", "K1"), F("K2", "B", "_e")], "c", "f"))
    else:
        raise ValueError((X, Y))
    return T


def hk_networks_ff_matter(species):
    """matter outputs of fhat fhat: -8 sqrt2 i (t_A)^M_K (t_B)^L_M Psi^K phib_L + 8 sqrt2 i (t_A)^K_M (t_B)^M_L phib_K Psi^L"""
    I_ = sp.I
    T = []
    for m in species:
        r = lambda a, i, j, m=m: ("r", m, a, i, j)
        T.append((-8 * sp.sqrt(2) * I_ * I_ * I_, [r("A", "_m", "K1"), r("B", "K2", "_m")], "Psi:" + m, "phib:" + m))
        T.append((8 * sp.sqrt(2) * I_ * I_ * I_, [r("A", "K1", "_m"), r("B", "_m", "K2")], "phib:" + m, "Psi:" + m))
    return T


def hk_side(X, Y, chans, species):
    acc = defaultdict(dict)
    pre_in = sp.Integer(1)
    for k in (X.split(":")[0], Y.split(":")[0]):
        if k == "f":
            pre_in *= sp.I / 2
    terms = hk_networks(X, Y)
    if X == "f" and Y == "f":
        terms += hk_networks_ff_matter(species)
    al, be = DP.al, DP.be
    y = sp.symbols("y1:4")
    for code in chans:
        ext = code.split(".")
        for coef, facs, E1, E2 in terms:
            e1, e2 = E1.split(":")[0], E2.split(":")[0]
            for assign in ((0, 1), (1, 0)):
                legE = {assign[0]: e1, assign[1]: e2}
                if not all(CC._field_matches(legE[l], ext[l]) for l in (0, 1)):
                    continue
                # matter species of the output must match the channel
                ok = True
                for l, E in ((assign[0], E1), (assign[1], E2)):
                    if ":" in E and not ext[l].endswith(E.split(":")[1]):
                        ok = False
                if not ok:
                    continue
                ren = {"K1": "C" if assign[0] == 0 else "D", "K2": "D" if assign[1] == 1 else "C"}
                f2 = [tuple(ren.get(x, x) for x in f) for f in facs]
                c = canon(f2)
                if c is None:
                    continue
                U = AN.bp if assign[0] == 0 else AN.cp
                Vv = AN.cp if assign[1] == 1 else AN.bp
                sign = (-1) ** (CC.PAR[e1] * CC.PAR[e2]) if assign == (1, 0) else 1
                eps = U[0] * Vv[1] - U[1] * Vv[0]
                lett = sp.Integer(1)
                for site, E in ((assign[0], e1), (assign[1], e2)):
                    lett *= {"c": CC.cc[site], "phib": CC.PB[site], "Psi": CC.PS[site], "f": -2 * sp.I * CC.FF[site]}[E]
                dens = sp.expand(coef * sp.Rational(-1, 2) * eps * lett * sign * pre_in)
                nodes = [sp.I * sum(al[i] * a0 + be[i] * b0 for i, (a0, b0) in enumerate(zip(q0, q1))) for q0, q1 in
                         ((U, Vv), ((0, 0), (U[0] + Vv[0], U[1] + Vv[1])), ((U[0] + Vv[0], U[1] + Vv[1]), (0, 0)))]
                integ = EX.integrate_simplex(dens, y, nodes)
                for bk, cf in reduce(*c).items():
                    EX.add_into(acc[bk], integ, cf)
    return acc


def compare(model, X, Y, chans, species):
    dr, one = dr_side(model, X, Y, chans)
    hk = hk_side(X, Y, chans, species)
    keys = set(dr) | set(hk)
    res = {}
    for k in keys:
        diff = {}
        EX.add_into(diff, dr.get(k, {}), 1)
        EX.add_into(diff, hk.get(k, {}), -1)
        diff = EX.simplify_map(diff)
        res[str(k)] = dict(equal=not diff, DR=bool(EX.simplify_map(dict(dr.get(k, {})))), HK=bool(hk.get(k)))
    return res, one


if __name__ == "__main__":
    assert check_rules()
    model = sys.argv[1] if len(sys.argv) > 1 else "su3_3_3b"
    sps = ["P1"]
    fams = [("f", "phib:P1", ["SbP1.L"]), ("phib:P1", "f", ["SbP1.L"]), ("f", "Psi:P1", ["LP1.L"]),
            ("Psi:P1", "f", ["LP1.L"]), ("phib:P1", "Psi:P1", ["L.L"]), ("Psi:P1", "phib:P1", ["L.L"]),
            ("f", "f", ["L.V", "SbP1.LP1"])]
    if len(sys.argv) > 2:
        fams = [f for f in fams if f"{f[0]} {f[1]}" in sys.argv[2:]]
    out = {}
    for X, Y, chans in fams:
        try:
            res, one = compare(model, X, Y, chans, sps)
        except FileNotFoundError as e:
            print(X, Y, "not yet computed"); continue
        allok = all(v["equal"] for v in res.values())
        out[f"{X} {Y}"] = dict(networks=res, all_equal=allok)
        print(f"{X:9s} {Y:9s} general (g, R): every basis network equal: {allok}   networks: {len(res)}", flush=True)
        for k, v in res.items():
            print("     ", "EQUAL " if v["equal"] else "DIFFER", k[:140])
    p = HERE / "gcompare.json"
    old = json.load(open(p)) if p.exists() else {}
    old.update(out)
    json.dump(old, open(p, "w"), indent=1)
