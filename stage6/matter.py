"""A charged chiral multiplet in a background Abelian gauge field (c, V_mu):
unit-charge action and an independent master-equation check."""
from ring import *
import setup2
from setup2 import symbolic, free_action, neg
from bvlin import Q as QS
from sym import SIGB, EPS, XI, II, bracket, nullspace

NM = 16                                   # matter coordinates per mode: 8 fields + 8 antifields
PHI, PSI, F_, PHIB, PSIB, FB = 0, 1, 3, 4, 5, 7
AF = 8
MPAR_F = [0, 1, 1, 0, 0, 1, 1, 0]
MPAR = MPAR_F + [1 - p for p in MPAR_F]
m = lambda I_, *d: ("m", I_, tuple(d))
bg = lambda J, *d: ("bg", J, tuple(d))    # J = 0: c ; 1..4: V_mu ; 5,6: lam ; 7: D ; 8,9: lamb


def structures():
    """named lists of (coefficient, ordered legs)"""
    T = {}
    T["V (dphib phi - phib dphi)"] = [t for mu in range(4) for t in
                                      ((1, [m(PHIB, mu), bg(1 + mu), m(PHI)]), (-1, [m(PHIB), bg(1 + mu), m(PHI, mu)]))]
    T["psib sigb V psi"] = [(II * EPS[a][b] * SIGB[mu][b][c], [m(PSIB + a), bg(1 + mu), m(PSI + c)])
                            for mu in range(4) for a in range(2) for b in range(2) for c in range(2)
                            if EPS[a][b] * SIGB[mu][b][c]]
    T["psib+ (sigb xi) V phib"] = [(SIGB[mu][a][0], [m(AF + PSIB + a), bg(1 + mu), m(PHIB)])
                                   for mu in range(4) for a in range(2) if SIGB[mu][a][0]]
    T["Fb+ (sigb xi) eps V psib"] = [(SIGB[mu][a][0] * EPS[a][b], [m(AF + FB), bg(1 + mu), m(PSIB + b)])
                                     for mu in range(4) for a in range(2) for b in range(2) if SIGB[mu][a][0] * EPS[a][b]]
    T["phi+ c phi"] = [(1, [m(AF + PHI), bg(0), m(PHI)])]
    T["psi+ c psi"] = [(1, [m(AF + PSI + a), bg(0), m(PSI + a)]) for a in range(2)]
    T["F+ c F"] = [(1, [m(AF + F_), bg(0), m(F_)])]
    T["phib+ c phib"] = [(1, [m(AF + PHIB), bg(0), m(PHIB)])]
    T["psib+ c psib"] = [(1, [m(AF + PSIB + a), bg(0), m(PSIB + a)]) for a in range(2)]
    T["Fb+ c Fb"] = [(1, [m(AF + FB), bg(0), m(FB)])]
    T["Fb+ (xi lam) phib"] = [(XI[a] * EPS[a][b], [m(AF + FB), bg(5 + b), m(PHIB)])
                              for a in range(2) for b in range(2) if XI[a] * EPS[a][b]]
    T["phib lam psi"] = [(EPS[a][b], [m(PHIB), bg(5 + a), m(PSI + b)]) for a in range(2) for b in range(2) if EPS[a][b]]
    T["D phib phi"] = [(1, [m(PHIB), bg(7), m(PHI)])]
    T["phi lamb psib"] = [(EPS[a][b], [m(PHI), bg(8 + a), m(PSIB + b)]) for a in range(2) for b in range(2) if EPS[a][b]]
    return T


def charged_action():
    """Unit-charge restriction of the covariant kinetic and source terms."""
    from historical_action import coefficients
    adj = coefficients(1)["matter"]
    out = {
        "V (dphib phi - phib dphi)": adj["dphib [V,phi]"],
        "psib sigb V psi": adj["psib sigb [V,psi]"],
        "psib+ (sigb xi) V phib": -adj["psib+ (sigb xi) [V,phib]"],
        "Fb+ (sigb xi) eps V psib": -adj["Fb+ (sigb xi) eps [V,psib]"],
        "Fb+ (xi lam) phib": -adj["Fb+ [xi lam, phib]"],
        "phib lam psi": adj["phib [lam,psi]"],
        "D phib phi": -adj["D [phib,phi]"],
        "phi lamb psib": -adj["phi [lamb,psib]"],
    }
    for name, charge, parity in (("phi", 1, 0), ("psi", 1, 1), ("F", 1, 0),
                                 ("phib", -1, 0), ("psib", -1, 1), ("Fb", -1, 0)):
        out[f"{name}+ c {name}"] = gq(-charge * (-1)**parity)
    return {k: out[k] for k in structures()}


def vertex(S, terms, out_base, in_base, k_out, k_in, bg_gen, p_bg, one):
    """instantiate a cubic structure on a pair of matter modes.
    out_base/in_base: first generator index of the modes with momentum -k_out / +k_in;
    bg_gen: {J: generator} for the background types present; momenta are 4-tuples of ring elements."""
    out = {}
    for cf, legs in terms:
        mpos = [i for i, l in enumerate(legs) if l[0] == "m"]
        for assign in ((0, 1), (1, 0)):                      # which matter leg sits on the outgoing mode
            coeff = one * cf
            gens = []
            ok = True
            for i, (kind, idx, derivs) in enumerate(legs):
                if kind == "bg":
                    if idx not in bg_gen:
                        ok = False; break
                    g, mom, sgn = bg_gen[idx], p_bg, 1
                else:
                    on_out = (mpos[assign[0]] == i)
                    g = (out_base if on_out else in_base) + idx
                    mom, sgn = (k_out, -1) if on_out else (k_in, 1)
                for mu in derivs:
                    coeff = coeff * II * mom[mu] * sgn
                gens.append(g)
            if not ok or not coeff:
                continue
            mono, s = (), 1
            for g in gens:
                r = S.mmul(mono, (g,))
                if r is None:
                    mono = None; break
                s *= r[0]; mono = r[1]
            if mono is None:
                continue
            v = coeff * s
            out[mono] = out[mono] + v if mono in out else v
    return S.clean(out)


def solve_couplings(twisted=True, drop=()):
    """numeric check: the cubic master equation with background BRST has a 1-dim solution space"""
    K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)); P = (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    KP = tuple(a + b for a, b in zip(K, P))
    modes = [K, neg(K), KP, neg(KP)]
    idx = {mm: i for i, mm in enumerate(modes)}
    par = MPAR * 4 + [1, 0, 0, 0, 0, 1, 1, 0, 1, 1]   # c, V_mu, lam, D, lamb
    pairs = [(idx[mm] * NM + A, idx[neg(mm)] * NM + AF + A) for mm in modes for A in range(8)]
    S = Space(par, pairs)
    BGC, BGV = 4 * NM, 4 * NM + 1
    sym_c, sym_v = symbolic("chiral"), symbolic("vector")
    # free twisted matter action on both mode pairs
    S2 = {}
    for mom in (K, KP):
        mdl, pos, sub = free_action(sym_c, mom, idx, (1, 0) if twisted else (0, 0))
        for (i, j), cf in mdl.S.items():
            cv = sp.nsimplify(sp.sympify(cf).subs(sub))
            if cv == 0:
                continue
            a, b = pos[i], pos[j]
            if a == b:
                mono, s = (a, a), 1
            else:
                s, mono = S.mmul((a,), (b,))
            S2[mono] = S2.get(mono, gq(0)) + gq(sp.expand(cv)) * s
    S2 = S.clean(S2)
    # background BRST: V_mu(p) -> M_vec[c, V_mu](p) c(p)
    subp = {QS[i]: sp.Rational(P[i].numerator, P[i].denominator) for i in range(4)}
    VEC2BG = {0: 1, 1: 2, 2: 3, 3: 4, 4: 5, 5: 6, 6: 8, 7: 9, 8: 7, 9: 0}     # stage-1 vector field index -> background type
    Mv = sym_v["Mbv"] + (sym_v["Ms"] if twisted else 0 * sym_v["Ms"])
    cols = {}
    for I_, J in VEC2BG.items():
        col = {}
        for K_, J2 in VEC2BG.items():
            e = sp.nsimplify(Mv[K_, I_].subs(subp))
            if e != 0:
                col[BGC + J2] = gq(sp.expand(e))
        if col:
            cols[BGC + J] = col
    Dbg = S.derivation(cols, 1)
    T = structures()
    names = [k for k in T if k not in drop]
    bgg = {J: BGC + J for J in range(10)}
    V = {k: vertex(S, T[k], idx[neg(KP)] * NM, idx[K] * NM, KP, K, bgg, P, gq(1)) for k in names}
    res = [S.add(bracket(S, S2, V[k]), Dbg(V[k])) for k in names]
    ns = nullspace(res)
    return names, ns


if __name__ == "__main__":
    xi_terms = ("psib+ (sigb xi) V phib", "Fb+ (sigb xi) eps V psib", "Fb+ (xi lam) phib")
    n0, ns0 = solve_couplings(twisted=False, drop=xi_terms)
    print("untwisted, gauge couplings only: solution space dimension", len(ns0))
    names, ns = solve_couplings()
    print("solution space dimension:", len(ns))
    for x in ns:
        nrm = gq(1) / x[1] if x[1] else gq(1)
        assert charged_action() == {k: v * nrm for k, v in zip(names, x)}
        for k, v in zip(names, x):
            print(f"   {k:28s} {v * nrm!r}")
