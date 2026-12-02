#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- audit item Ch6-0: the author's article_current/checks/{enumerate_konishi_open.py,
verify_ch06_all_pairs.py} against the literal Chapter 5 action and the independent C135 engine of this folder.

  A. run both author scripts (subprocess) and record their output;
  B. graph census: the author's 15 contractions vs the engine's physical graphs along QGF_{t,0} and QGF_{1,t'}; the
     author's vertex list (38) and propagator-support list (31 pairs) vs the engine's cubic terms and propagators;
  C. spinor-metric sign: q_{-a} q_+^a and q_{+a} q_-^a in Appendix A conventions; {Fbar_K, Fbar^{dd J}};
     (Q_BV + dsusy) psi_+ = i sqrt2 F; printed t-propagators <phi phibar>_t, <psi_- psibar>_t, <psibar psihat_+>_t;
  D. Konishi Q_std amplitudes eq:amp-S1..S5 graph by graph (engine) against the printed values;
  E. split weights 1/9, 2/9, 1/3, 1/3 and the t-dependence eq:amp-At / eq:amp-St;
  F. the Yukawa counterterm trio: the printed values and their cancellation (algebra), and the engine's uncut
     log(L/eps) coefficient of the W Wbar Yukawa triangle on O_Kon (O^CT);
  G. what verify_ch06_all_pairs.py actually executes (hard-coded inputs, comment-only 16-pair check).
Writes out/ch6_0_audit.json.
"""
import sys, json, subprocess, time, importlib.util
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from c135_twosite import *         # noqa
from c135_graphs import TriangleEngine, integrate, integrate_log_uncut, LINEMOM, vneg, K1, K3, contract, SPECIES
import c135_integrals as INT

RES = {}
L = sp.Symbol("L")


def rec(key, val):
    RES[key] = val
    print(key, "->", val if not isinstance(val, (dict, list)) else json.dumps(val, default=str)[:300], flush=True)


# ---------------------------------------------------------------------------------------------------------------- A
def part_A():
    for name in ("enumerate_konishi_open.py", "verify_ch06_all_pairs.py"):
        p = subprocess.run([sys.executable, str(ROOT / "article_current" / "checks" / name)], capture_output=True,
                           text=True, timeout=600)
        rec(f"A run {name}", {"returncode": p.returncode, "stdout": p.stdout.strip().splitlines()})


# ---------------------------------------------------------------------------------------------------------------- B
def author_module():
    spec = importlib.util.spec_from_file_location("en", ROOT / "article_current/checks/enumerate_konishi_open.py")
    en = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(en)
    return en


def author_triangles(en):
    tri = []
    for oname, olegs in en.OP_TERMS:
        for v1name, v1legs in en.VERTICES:
            for v2name, v2legs in en.VERTICES:
                for cut in (1, 2, 3):
                    found = set()
                    for a1 in range(len(v1legs)):
                        if not en.can_link(olegs[0], v1legs[a1], cut == 1):
                            continue
                        for b1 in range(len(v1legs)):
                            if b1 == a1:
                                continue
                            for b2 in range(len(v2legs)):
                                if not en.can_link(v2legs[b2], olegs[1], cut == 3):
                                    continue
                                for a2 in range(len(v2legs)):
                                    if a2 != b2 and en.can_link(v1legs[b1], v2legs[a2], cut == 2):
                                        found.add((v1legs[a1], v1legs[b1], v2legs[a2], v2legs[b2]))
                    for it in sorted(found):
                        tri.append((cut, oname, v1name, v2name) + it)
    return tri


NAME_MAP = {  # engine cubic term names -> author's vertex names (several author names per engine term)
    "VVV": ["V3_++-", "V3_+--"], "lbVlam": ["lambar_V+_lam-", "lambar_V-_lam+"], "phibVphi": ["mat_barphi_V+_phi",
    "mat_barphi_V-_phi"], "psibVpsi": ["mat_barpsi_V+_psi-", "mat_barpsi_V-_psi+"],
    "Yuk_phiblampsi": ["Yuk_barphi_lam+_psi-", "Yuk_barphi_lam-_psi+"], "Yuk_psiblbphi": ["Yuk_barpsi_lambar_phi"],
    "Dphibphi": ["mat_D_barphi_phi"], "W_Fphiphi": ["W_F_phi2"], "W_phipsipsi": ["W_phi_psi+_psi-"],
    "Wb_Fbphibphib": ["Wbar_barF_barphi2"], "Wb_phibpsibpsib": ["Wbar_barphi_barpsi2"],
    "BV_VcVd": ["BV_VcVd_+", "BV_VcVd_-"], "BV_VVlamd": ["BV_VV_lam+d", "BV_VV_lam-d"],
    "BV_clamlamd": ["BV_c_lam+_lam+d", "BV_c_lam-_lam-d"], "BV_clblbd": ["BV_c_lambar_lambard"],
    "BV_VlbDd": ["BV_V-_lambar_Dd"], "BV_cDDd": ["BV_c_D_Dd"], "BV_cccd": ["BV_cc_cd"],
    "BV_cphiphid": ["BV_c_phi_phid"], "BV_cpsipsid": ["BV_c_psi+_psi+d", "BV_c_psi-_psi-d"], "BV_cFFd": ["BV_c_F_Fd"],
    "BV_cphibphibd": ["BV_c_barphi_barphid"], "BV_Vphibpsibd": ["BV_susy_V-_barphi_barpsid"],
    "BV_cpsibpsibd": ["BV_c_barpsi_barpsid"], "BV_VpsibFbd": ["BV_susy_V-_barpsi_barFd"],
    "BV_lamphibFbd": ["BV_susy_lam-_barphi_barFd"], "BV_cFbFbd": ["BV_c_barF_barFd"],
}

AUTH_SPECIES = {"phib": "barphi", "phibd": "barphid", "phi": "phi", "phid": "phid", "psib": "barpsi",
                "psibd": "barpsid", "psi+": "psi+", "psi+d": "psi+d", "psi-": "psi-", "psi-d": "psi-d", "Fbd": "barFd",
                "Fb": "barF", "F": "F", "Fd": "Fd", "c": "c", "cd": "cd", "cp": "cp", "cpd": "cpd", "D": "D",
                "Dd": "Dd", "Bp": "Bp", "Bpd": "Bpd", "lb": "lambar", "lbd": "lambard", "lam+": "lam+", "lam-": "lam-",
                "lam+d": "lam+d", "lam-d": "lam-d"}


def vec_species(L):
    """V_mu components -> V+/V- support labels (by sigma^mu_{a adot} components)"""
    return L


def part_B():
    en = author_module()
    tri = author_triangles(en)
    rec("B author: #vertices (cubic, quartic)", [len(en.VERTICES), sum(1 for v in en.VERTICES if len(v[1]) == 3),
                                                 sum(1 for v in en.VERTICES if len(v[1]) == 4)])
    rec("B author: #triangle contractions", len(tri))
    ops = gauge_family_ops(1)
    census = {}
    for fam in ("t", "tp"):
        E = TriangleEngine(family_op(fam, ops))
        res = E.pair("phib", "psihat")
        labs = []
        for lab in res:
            m = lab[0]
            Ycomp = "O_barFd" if lab[6] == "Fbd" else "O_psi+"
            labs.append((m, Ycomp, NAME_MAP[lab[7]][0], NAME_MAP[lab[8]][0],
                         AUTH_SPECIES[lab[2]], AUTH_SPECIES[lab[3]], AUTH_SPECIES[lab[4]], AUTH_SPECIES[lab[5]]))
        census[fam] = sorted(labs)
    # author entries mapped to the same key (cut, O-term, v1, v2, a1, b1, a2, b2)
    auth = sorted({(t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7]) for t in tri})

    def norm(e):     # author's Yukawa names differ only by spinor component; use first-name convention
        return e
    union = sorted(set(census["t"]) | set(census["tp"]))
    rec("B engine physical graphs for O_Kon along QGF_{t,0} / QGF_{1,t'} / union",
        [len(census["t"]), len(census["tp"]), len(union)])
    rec("B author 15 == engine union (same (cut, O-component, V1, V2, internal legs))", auth == union)
    rec("B author list minus engine", sorted(set(auth) - set(union)))
    rec("B engine minus author list", sorted(set(union) - set(auth)))
    # classification of the 15
    classes = {"Yukawa-BRST": 0, "W Wbar": 0, "BRST-BRST": 0}
    for e in union:
        vs = (e[2], e[3])
        if any(v.startswith("W") for v in vs):
            classes["W Wbar"] += 1
        elif any(v.startswith("Yuk") for v in vs):
            classes["Yukawa-BRST"] += 1
        else:
            classes["BRST-BRST"] += 1
    rec("B classification of the 15 component graphs", classes)
    # graphs alive at t = 0 (Q_std)
    E0 = TriangleEngine(QGF_cov(1))
    r0 = E0.pair("phib", "psihat")
    rec("B physical graphs alive in Q_std (t = 0)", sorted((l[0], l[7], l[8], l[6]) for l in r0))
    # vertex coverage
    eng_names = sorted({T.name for T in cubic_terms()})
    mapped = sorted({a for n in eng_names for a in NAME_MAP.get(n, [n])})
    auth_cubic = sorted(v[0] for v in en.VERTICES if len(v[1]) == 3)
    rec("B author's 36 cubic vertices == engine cubic terms (mapped)", mapped == auth_cubic)
    rec("B cubic vertices only in engine / only in author", [sorted(set(mapped) - set(auth_cubic)),
                                                            sorted(set(auth_cubic) - set(mapped))])
    # propagator support: union over both families and s in {0, 1/2, 1}
    def sp_lab(L_):
        if L_[0] == "V":
            return "Vd" if L_.endswith("d") else "V"
        return AUTH_SPECIES.get(SPECIES[L_], SPECIES[L_])
    sup = set()
    for fam in ("t", "tp"):
        E = TriangleEngine(family_op(fam, ops))
        for (u, v), N in E.P.items():
            sup.add(tuple(sorted((sp_lab(u), sp_lab(v)))))
    auth_sup = set()
    for a, b in en.PROP_PAIRS_ANY_T:
        aa = "V" if a in ("V+", "V-") else ("Vd" if a in ("V+d", "V-d") else a)
        bb = "V" if b in ("V+", "V-") else ("Vd" if b in ("V+d", "V-d") else b)
        auth_sup.add(tuple(sorted((aa, bb))))
    rec("B propagator support (species, V+/V- merged): engine-only pairs", sorted(sup - auth_sup))
    rec("B propagator support: author-only pairs", sorted(auth_sup - sup))


# ---------------------------------------------------------------------------------------------------------------- C
def part_C():
    K = [Poly.var(i) for i in range(4)]
    mp = Poly()
    pm = Poly()
    for ad in range(2):
        mp = mp + dbis(K, 1, ad) * dbis_up(K, 0, ad)     # q_{-a} q_+^a
        pm = pm + dbis(K, 0, ad) * dbis_up(K, 1, ad)     # q_{+a} q_-^a
    q2_ = ksq(K)
    rec("C q_{-a} q_+^a = ? q^2", "+q^2" if (mp - q2_).iszero() else ("-q^2" if (mp + q2_).iszero() else "other"))
    rec("C q_{+a} q_-^a = ? q^2", "+q^2" if (pm - q2_).iszero() else ("-q^2" if (pm + q2_).iszero() else "other"))
    rec("C {Fbar, Fbar^dd} (antibracket of letters)", str(omega("Fb", "Fbd")))
    rec("C (Q_BV + dsusy) psi_+", {k: str(v) for k, v in op_sum(QBV_printed(), dsusy_printed())("psi+", K).items()})
    # printed t-propagators of the Konishi Yukawa triangle
    ops = gauge_family_ops(1)
    G = family_op("t", ops)
    K = [Poly.var(4 + i) for i in range(4)]       # print k as p1 (bispinor printer acts on p1, p2)
    out = {"convention": "<Phi1(-k) Phi2(k)> numerator, k_{a adot} printed as p1_{a adot}, s = t"}
    out["<phi(-k) phibar(k)>_t"] = str(poly_to_bispinor(prop_numerator(G, "phi", "phib", K)))
    for ad in range(2):
        out[f"<psi_-(-k) psibar_{'+-'[ad]}(k)>_t"] = str(sp.factor(poly_to_bispinor(prop_numerator(G, "psi-", f"psib{SPIN[ad]}", K))))
        # psibar^adot (upper) with psihat_+ = psi_+ - i sqrt2 Fbar^dd
        tot = Poly()
        for bd in range(2):
            e = EPS_UP[ad][bd]
            if e.iszero():
                continue
            tot = tot + (prop_numerator(G, f"psib{SPIN[bd]}", "psi+", K)
                         + prop_numerator(G, f"psib{SPIN[bd]}", "Fbd", K).scale(-IR2)).scale(e)
        out[f"<psibar^{'+-'[ad]}(-k) psihat_+(k)>_t"] = str(sp.factor(poly_to_bispinor(tot)))
    rec("C t-propagators (engine, k_{a adot} written p1_{a adot}, s = t)", out)


# ---------------------------------------------------------------------------------------------------------------- D, E
def part_DE():
    ops = gauge_family_ops(1)
    E = TriangleEngine(family_op("t", ops))
    res = E.pair("phib", "psihat")
    # Q_std graphs: group by (cut, V1, V2) summing psihat components
    groups = {}
    for lab, d in res.items():
        key = (lab[0], lab[7], lab[8])
        if key == (3, "Yuk_psiblbphi", "BV_cFbFbd"):      # the article counts the c Fbar Fbar^dd vertex (0<t<1) in Gamma_{O,psi+}
            key = (3, "Yuk_psiblbphi", "BV_cpsipsid")
        for kk, num in d.items():
            groups.setdefault(key, {})
            groups[key] = ts_add(groups[key], {kk: integrate(num, lab[0])})
    from ch6_3_allpairs import at_s
    # printed amplitudes A(Gamma) = -J G, C = +J i sqrt2 g^2/(16 pi^2) t t  =>  G = -i sqrt2 [bracket]
    ck, cs = colour_key("t", ["o1", "k", "x"], "t", ["o2", "y", "k"])
    def contr(site_p, Z1, Z2, cr, cl):
        """[cr + cl L] p_{site,+a} Z1(p1) lbar^a(...)  with lbar^a = eps^{ab} lbar_b, as a two-site object"""
        out = {}
        for ad in range(2):
            for bd in range(2):
                e = EPS_UP[ad][bd]
                if e.iszero():
                    continue
                P = pbis(site_p, 0, ad).scale(e * cs)
                z1 = Z1 if Z1 == "c" else f"lb{SPIN[bd]}"
                z2 = Z2 if Z2 == "c" else f"lb{SPIN[bd]}"
                out = ts_add(out, {(ck, z1, z2): [P.scale(cr), P.scale(-cl), P.scale(cl)]})
        return out
    mI = Q2(0, 0, 0, -1)     # -i sqrt2
    h = Fr(1, 2)
    printed = {
        "S1 Gamma_{O,phibar}": (1, ts_add(contr(1, "c", "lb", Fr(1, 6), 0), contr(2, "c", "lb", Fr(1, 12), -h))),
        "S2 Gamma_{QME,phi}": (2, ts_add(contr(1, "c", "lb", Fr(1, 12), h), contr(2, "c", "lb", Fr(-1, 12), h))),
        "S3 Gamma_{QME,psibar}": (2, {k: [x.scale(-1) for x in v] for k, v in
                                      ts_add(contr(1, "lb", "c", Fr(-1, 12), -h), contr(2, "lb", "c", Fr(1, 12), -h)).items()}),
        "S4 Gamma_{O,psi+}": (3, {k: [x.scale(-1) for x in v] for k, v in
                                  ts_add(contr(1, "lb", "c", Fr(1, 12), h), contr(2, "lb", "c", Fr(1, 6), 0)).items()}),
    }
    name_of = {(1, "BV_cphibphibd", "Yuk_psiblbphi"): "S1 Gamma_{O,phibar}",
               (2, "BV_cphiphid", "Yuk_psiblbphi"): "S2 Gamma_{QME,phi}",
               (2, "Yuk_psiblbphi", "BV_cpsibpsibd"): "S3 Gamma_{QME,psibar}",
               (3, "Yuk_psiblbphi", "BV_cpsipsid"): "S4 Gamma_{O,psi+}",
               (3, "W_Fphiphi", "Wb_Fbphibphib"): "S5 Gamma_{O,W Wbar}"}
    outD = {}
    CD = ColourData("su2_2+2+1")
    for key, g in groups.items():
        if key not in name_of:
            continue
        g0 = at_s(g, 0)
        nm = name_of[key]
        entry = {"engine G (s_1 units 1/16pi^2)": ts_pretty(g0)}
        if nm in printed:
            want = {k: [x.scale(mI) for x in v] for k, v in printed[nm][1].items()}
            entry["matches printed (G = -i sqrt2 [bracket])"] = ts_iszero(ts_add(g0, want, -1))
        else:
            # S5 printed A = +J i sqrt2 L W W F phibar  <=>  G = -i sqrt2 L
            ckw, csw = colour_key("W", ["x", "o1", "k"], "Wb", ["y", "k", "o2"])
            P = Poly.const(Q2(0, 0, 0, -1) * csw)
            want = {(ckw, "F", "phib"): [Poly(), P.scale(-1), P]}
            entry["matches printed eq:amp-S5-WWb"] = ts_iszero(ts_add(g0, want, -1))
            entry["matches sign-flipped eq:amp-S5-WWb"] = ts_iszero(ts_add(g0, want, 1))
        # t-dependence: g(s) == (1-s) g(0)  (Yukawa-BRST)  or (1-s)^2 g(0) (W Wbar)
        s = Poly.var(SVAR)
        fac = (Poly.const(1) - s) if "W" not in key[1] else (Poly.const(1) - s) * (Poly.const(1) - s)
        scaled = {k: [x * fac for x in v] for k, v in g0.items()}
        entry["t-dependence (1-t) [Yukawa] or (1-t)^2 [W Wbar] (psihat components summed)"] = ts_iszero(ts_add(g, scaled, -1))
        outD[nm] = entry
    rec("D Konishi Q_std graphs vs eq:amp-S1..S5", outD)
    # E: split weights along t (family t, BRST-BRST graphs) and along t'
    Ttot = {}
    for g in groups.values():
        Ttot = ts_add(Ttot, g)
    split = at_s(Ttot, 1)
    outE = {}
    ref = split[next(iter(split))][0]
    e0 = next(iter(ref))
    for key, g in sorted(groups.items(), key=str):
        if key[1].startswith("BV") and key[2].startswith("BV"):
            # ratio to Theta_split as polynomial in s (same single key structure)
            kk = next(iter(g))
            r = g[kk][0]
            ratio = {}
            for e, c in r.items():
                if e[:12] == e0[:12]:
                    ratio[e[12]] = c / ref[e0]
            outE[f"cut {key[0]}: {key[1]} x {key[2]}"] = str(sp.expand(sum(v.sym() * sp.Symbol('t') ** k for k, v in ratio.items())))
    rec("E split-type graphs / Theta_split along t (psihat components summed per cut)", outE)


# ---------------------------------------------------------------------------------------------------------------- F
def uncut_triangle(E, Xname, Yname):
    """all-P triangles O V1 V2 (Wick(O S1 S2), coefficient +1); returns dict (ck, o1, o2) -> numerator"""
    Xlc, _ = bps_letter(Xname, vneg(K1))
    Ylc, _ = bps_letter(Yname, K3)
    out = {}
    for x, cx in Xlc.items():
        for a1, lst1 in E.V1.items():
            if not (E.linked(x, a1, False) or E.linked(a1, x, False)):
                continue
            for e1 in lst1:
                T1 = E.terms[e1[0]]
                b1 = T1.letters[e1[2]]
                for y, cy in Ylc.items():
                    for (a2, b2), lst2 in E.V2.items():
                        if not (E.linked(b1, a2, False) or E.linked(a2, b1, False)):
                            continue
                        if not (E.linked(b2, y, False) or E.linked(y, b2, False)):
                            continue
                        for e2 in lst2:
                            T2 = E.terms[e2[0]]
                            _, iA, iB, iE = e1
                            _, jA, jB, jE = e2
                            seq = [(x, ("o", 0)), (y, ("o", 1))] + [(T1.letters[i], ("v1", i)) for i in range(3)] + \
                                  [(T2.letters[i], ("v2", i)) for i in range(3)]
                            legmom = {("o", 0): "-k1", ("o", 1): "k3", ("v1", iA): "k1", ("v1", iB): "-k2",
                                      ("v2", jA): "k2", ("v2", jB): "-k3"}
                            sign, kern, ok = 1, Poly.const(1), True
                            for la, lb in ((("o", 0), ("v1", iA)), (("v1", iB), ("v2", jA)), (("o", 1), ("v2", jB))):
                                s_, left, right, seq = contract(seq, la, lb)
                                sign *= s_
                                P = E.prop(left[0], right[0], legmom[right[1]])
                                if P is None:
                                    ok = False
                                    break
                                kern = kern * P
                            if not ok:
                                continue
                            if seq[0][1][0] == "v2":
                                if par(seq[0][0]) * par(seq[1][0]) % 2:
                                    sign = -sign
                                seq = [seq[1], seq[0]]
                            num = (kern * cx * cy * E.vertex_factor(1, *e1) * E.vertex_factor(2, *e2)).scale(sign)
                            lab1 = [None] * 3
                            lab1[iA], lab1[iB], lab1[iE] = "x", "k", "o1"
                            lab2 = [None] * 3
                            lab2[jA], lab2[jB], lab2[jE] = "k", "y", "o2"
                            ck, cs = colour_key(T1.colour[0], [lab1[i] for i in T1.colour[1]], T2.colour[0],
                                                [lab2[i] for i in T2.colour[1]])
                            if ck is None or num.iszero():
                                continue
                            kk = (ck, seq[0][0], seq[1][0], T1.name, T2.name)
                            out[kk] = out.get(kk, Poly()) + num.scale(cs)
    return out


def part_F():
    # algebraic cancellation of the printed trio
    lg, t = sp.symbols("log_eps_mu2 t")
    pi = sp.pi
    i, r2 = sp.I, sp.sqrt(2)
    A, B = sp.symbols("WWb_ILM_JMN_phibN_FL WWb_LMN_JMN_phibI_FL")   # the two tensor structures (times phibar F)
    s0OCT = -(1 - t) ** 2 / (16 * pi ** 2) * lg * i * r2 * A          # s_0 acting with Q psi_+ = i sqrt2 F
    br = -i * r2 * (-(1 - t) ** 2 / (32 * pi ** 2) * lg) * (-1) * B    # {S^CT, -i sqrt2 phibar_I Fbar^{dd J}}_0
    s0O_ct = -i * r2 * (1 - t) ** 2 / (16 * pi ** 2) * lg * (A + B / 2)
    rec("F printed trio: s_0(O^CT) + {S^CT, O}_0 - (s_0 O)^CT", str(sp.simplify(s0OCT + br - s0O_ct)))
    # engine: uncut W Wbar Yukawa triangle on O_Kon along QGF_{t,0}
    ops = gauge_family_ops(1)
    E = TriangleEngine(family_op("t", ops))
    un = uncut_triangle(E, "phib", "psihat")
    out = {}
    for (ck, o1, o2, n1, n2), num in un.items():
        if not ("W" in n1 or "W" in n2):
            continue
        lgc = integrate_log_uncut(num)
        if lgc.iszero():
            continue
        out[f"{n1} x {n2}: {' '.join(f[0] + str(list(f[1:])) for f in ck)} {o1}(p1) {o2}(p2)"] = \
            str(sp.factor(poly_to_bispinor(lgc).subs(sp.Symbol("s"), sp.Symbol("t"))))
    rec("F engine: coefficient of log(L/eps)/(16 pi^2) of the uncut W Wbar triangles on phibar_I psihat^J "
        "(O^CT = minus this, log(L/eps) = -log(eps mu^2))", out)


# ---------------------------------------------------------------------------------------------------------------- G
def part_G():
    import ast
    src = (ROOT / "article_current/checks/verify_ch06_all_pairs.py").read_text()
    tree = ast.parse(src)
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            stm = [n for n in node.body if not (isinstance(n, ast.Expr) and isinstance(getattr(n, "value", None), ast.Constant))]
            kinds = [type(n).__name__ for n in stm]
            asserts = sum(1 for n in ast.walk(node) if isinstance(n, ast.Assert))
            out[node.name] = {"executable statements": len(stm), "statement kinds": kinds, "asserts": asserts}
    rec("G verify_ch06_all_pairs.py: executable content per function (comments/docstrings excluded)", out)


if __name__ == "__main__":
    t0 = time.time()
    part_A()
    part_B()
    part_C()
    part_DE()
    part_F()
    part_G()
    INT.save()
    RES["_elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "out" / "ch6_0_audit.json").write_text(json.dumps(RES, indent=1, default=str))
