#!/usr/bin/env python3
r"""Stage 36 / ch6_0_3 -- audit item Ch6-3: all 16 ordered BPS pairs, graph by graph, in the canonical unshifted BV
conventions of Chapter 5 (C135), along the two affine gauge families of lem:gauges:

  family 't' : QGF_{t,0}  = (1-t) Q_std + t Q_mid      (s = t;  s = 0 is Q_std, s = 1 is Q_mid)
  family 'tp': QGF_{1,t'} = (1-t') Q_mid + t' Q_split  (s = t'; s = 1 is Q_split)

For every pair (X, Y) (X on line 1, Y on line 3) and family:
  * every cut triangle (physical graph = cut line + species on the six internal leg ends + vertex types), its finite
    part, its 1/eps part (must vanish per physical graph), as exact polynomials in s;
  * Theta(s) = sum of graphs; checks: no 1/eps; degree in s <= 2; Q Theta = 0 (two-site); (iota pi x iota pi) Theta(s)
    = 1/4 K_hol(X,Y) of eq:all-16-general for all s (two colour models); Theta = (iota pi x iota pi) Theta +
    Q h^(2) Theta exactly (eq:two-leg-Theta-homotopy); no logarithm survives in the class;
  * per-graph weights w = class(graph)/line of K_hol (log(3/2) parts separated);
  * the explicit primitive h^(2)_{ac,0} Theta(s).
Konishi extras: eq:amp-S1..S5, the article's H_Kon(t) (printed sign and corrected sign).
Output: out/pairs/<X>__<Y>.json, out/allpairs_summary.json.  Units 1/(16 pi^2); couplings stripped.
Usage: python3 ch6_3_allpairs.py [X Y]   (default: all 16 ordered pairs)
"""
import sys, json, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c135_twosite import *         # noqa
from c135_graphs import TriangleEngine, integrate
import c135_integrals as INT

OUT = HERE / "out" / "pairs"
OUT.mkdir(parents=True, exist_ok=True)
CDS = [ColourData("su2_2+2+1"), ColourData("su2_3+3+3")]
OPS = gauge_family_ops(1)
ENG = {}


def engine(fam):
    if fam not in ENG:
        ENG[fam] = TriangleEngine(family_op(fam, OPS), tag=fam)
    return ENG[fam]


def at_s(A, sval):
    """evaluate the s-variable (index 12) of a two-site object at a rational"""
    out = {}
    for k, trip in A.items():
        new = []
        for P in trip:
            Q = Poly()
            for e, c in P.items():
                ee = e[:12] + (0,)
                v = c * Q2(Fr(sval) ** e[12])
                Q = Q + Poly({ee: v}) if not v.iszero() else Q
            new.append(Q)
        out[k] = new
    return ts_clean(out)


def s_degree(A):
    return max((e[12] for trip in A.values() for P in trip for e in P), default=0)


def has_logs(A):
    return any(not (trip[1].iszero() and trip[2].iszero()) for trip in A.values())


def lines_of(X, Y):
    """the separate printed lines of 1/4 K_hol as two-site objects"""
    return [ln[1] for ln in khol_lines(X, Y)]


def line_names(X, Y):
    return [f"{ln[2]}(p1) {ln[3]}(p2): {ln[0]}" for ln in khol_lines(X, Y)]


def weight(cls, line, CD, xk, yk):
    """class = w * line (w = (rat, log2, log3)) after symmetrisation and numeric colour; None if not proportional"""
    NA = numeric(symmetrize(cls), CD, xk, yk)
    NL = numeric(symmetrize(line), CD, xk, yk)
    if not NL:
        return None
    w = []
    for part in range(3):
        wpart = None
        for k in set(NA) | set(NL):
            a = NA.get(k, [Poly()] * 3)[part]
            l = NL.get(k, [Poly()] * 3)[0]
            if l.iszero():
                if not a.iszero():
                    return None
                continue
            e0 = next(iter(l))
            r = a.get(e0, ZERO) / l[e0]
            if not (a - l.scale(r)).iszero():
                return None
            if wpart is None:
                wpart = r
            elif not (wpart - r).iszero():
                return None
        w.append(wpart if wpart is not None else ZERO)
    return w


def decompose(cls, lines, CD, xk, yk):
    """class = sum_l w_l line_l (symmetrised, numeric colour); w_l = (rat, log2, log3); None if no solution"""
    NA = numeric(symmetrize(cls), CD, xk, yk)
    NLs = [numeric(symmetrize(ln), CD, xk, yk) for ln in lines]
    # flatten to scalar components: (key, exponent) -> value
    comps = set()
    for N in [NA] + NLs:
        for k, trip in N.items():
            for part in trip:
                for e in part:
                    comps.add((k, e))
    comps = sorted(comps, key=str)
    def vec(N, part):
        return [N.get(k, [Poly()] * 3)[part].get(e, ZERO) for (k, e) in comps]
    M = [vec(N, 0) for N in NLs]                   # lines are rational
    ws = []
    for part in range(3):
        b = vec(NA, part)
        # Gaussian elimination on columns = lines
        n = len(M)
        rows = [[M[j][i] for j in range(n)] + [b[i]] for i in range(len(comps))]
        piv, r = [], 0
        for c in range(n):
            pr = next((i for i in range(r, len(rows)) if not rows[i][c].iszero()), None)
            if pr is None:
                continue
            rows[r], rows[pr] = rows[pr], rows[r]
            inv = rows[r][c].inv()
            rows[r] = [x * inv for x in rows[r]]
            for i in range(len(rows)):
                if i != r and not rows[i][c].iszero():
                    f = rows[i][c]
                    rows[i] = [x - f * y for x, y in zip(rows[i], rows[r])]
            piv.append(c)
            r += 1
        if any(not rows[i][n].iszero() for i in range(r, len(rows))):
            return None
        if len(piv) < n:
            return None
        w = [ZERO] * n
        for i, c in enumerate(piv):
            w[c] = rows[i][n]
        ws.append(w)
    return [[ws[0][l], ws[1][l], ws[2][l]] for l in range(len(M))]


def wstr(w, svar=False):
    if w is None:
        return "not proportional to this line"
    r, l2, l3 = [x.sym() for x in w]
    if sp.simplify(l2 + l3) == 0:
        return str(sp.nsimplify(r + l3 * sp.Symbol("L")))
    return str(r + l2 * sp.Symbol("log2") + l3 * sp.Symbol("log3"))


def run_pair(X, Y):
    t0 = time.time()
    xk, yk = LETTER_COLOUR[X], LETTER_COLOUR[Y]
    rec = {"pair": [X, Y], "families": {}}
    pred = khol_quarter(X, Y)
    lines = lines_of(X, Y)
    for fam in ("t", "tp"):
        E = engine(fam)
        res = E.pair(X, Y)
        graphs = []
        Theta = {}
        div_any = False
        for lab, d in sorted(res.items(), key=str):
            g, gd = {}, {}
            for kk, num in d.items():
                g = ts_add(g, {kk: integrate(num, lab[0])})
                gd = ts_add(gd, {kk: integrate(num, lab[0], "div1")})
                gd2 = integrate(num, lab[0], "div2")
                assert all(x.iszero() for x in gd2), ("1/eps^2", lab)
            g, gd = ts_clean(g), ts_clean(gd)
            if gd:
                div_any = True
            Theta = ts_add(Theta, g)
            entry = {"cut_line": lab[0], "letters": {"X": lab[1], "V1_line1": lab[2], "V1_line2": lab[3],
                                                     "V2_line2": lab[4], "V2_line3": lab[5], "Y": lab[6]},
                     "vertices": [lab[7], lab[8]], "finite": ts_pretty(g), "one_over_eps": ts_pretty(gd)}
            if fam == "t":
                g0 = at_s(g, 0)
                entry["Q_std_finite"] = ts_pretty(g0)
                cls0 = IPIP(g0)
                entry["Q_std_class"] = ts_pretty(cls0)
                dec = decompose(cls0, lines, CDS[0], xk, yk) if lines else None
                entry["Q_std_weights"] = [wstr(w) for w in dec] if dec else ("0" if ts_iszero(cls0) else "no decomposition")
            if fam == "tp":
                g1 = at_s(g, 1)
                entry["Q_split_finite"] = ts_pretty(g1)
                dec = decompose(IPIP(g1), lines, CDS[0], xk, yk) if lines else None
                entry["Q_split_weights"] = [wstr(w) for w in dec] if dec else ("0" if ts_iszero(IPIP(g1)) else "no decomposition")
            graphs.append(entry)
        cls = IPIP(Theta)
        hT = h2(Theta)
        ident = ts_add(ts_add(Theta, cls, -1), Q2site(hT), -1)
        checks = {
            "n_component_graphs": E.last_count,
            "n_physical_graphs": len(res),
            "no_1/eps_per_physical_graph": not div_any,
            "degree_in_s": s_degree(Theta),
            "Q_Theta_zero": ts_iszero(Q2site(Theta)),
            "class_has_no_logs": not has_logs(cls),
            "class_equals_quarter_Khol_su2_2+2+1": numeric_equal(cls, pred, CDS[0], xk, yk)[0],
            "class_equals_quarter_Khol_su2_3+3+3": numeric_equal(cls, pred, CDS[1], xk, yk)[0],
            "Theta = ipip Theta + Q h2 Theta (exact)": ts_iszero(ident),
            "class_s_independent": ts_iszero(ts_add(cls, at_s(cls, 0), -1)),
            "raw_equals_class_at_split(s=1)" if fam == "tp" else "raw_equals_class_at_Qmid(s=1)":
                ts_iszero(ts_add(at_s(Theta, 1), at_s(cls, 1), -1)),
        }
        rec["families"][fam] = {
            "checks": checks,
            "Theta": ts_pretty(Theta),
            "class": ts_pretty(cls),
            "h2_Theta": ts_pretty(hT),
            "graphs": graphs,
        }
        if fam == "t":
            rec["Q_std_Theta"] = ts_pretty(at_s(Theta, 0))
            rec["Q_std_h2_Theta"] = ts_pretty(at_s(hT, 0))
            rec["_Theta_t"] = Theta
        else:
            rec["Q_split_Theta"] = ts_pretty(at_s(Theta, 1))
    rec["prediction_quarter_Khol"] = ts_pretty(pred)
    rec["Khol_lines (order of the weight lists)"] = line_names(X, Y)
    rec["seconds"] = round(time.time() - t0, 1)
    return rec


def konishi_extras(Theta_t):
    """eq:amp-S1..S5 (sum over graphs with the same cut and vertices), H_Kon(t) printed and corrected"""
    out = {}
    L = sp.Symbol("L")
    # H_Kon(t)/J  in units 1/(16 pi^2), couplings stripped:
    #  i sqrt2/4 (1-s) tt [ (1/2 + L) (d_{+a} c)(p1) V_+^a(p2) - (1/2 - L) V_{+a}(p1) (d_+^a c)(p2) ]
    #  + sign_WW * i sqrt2 (1-s)^2 L  W W P_ac0(F)(p1) phibar(p2)
    s = Poly.var(SVAR)
    oms = Poly.const(1) - s
    ck, cs = colour_key("t", ["o1", "k", "x"], "t", ["o2", "y", "k"])
    def H(sign_WW, sign_g=1):
        h = {}
        for ad in range(2):
            # (d_{+a} c)(p1) V_+^a(p2): p1_{+a} c(p1) V_+^a(p2)
            for L_, c in Vbis_up(0, ad).items():
                P = (pbis(1, 0, ad) * c * oms).scale(Q2(0, 0, 0, Fr(sign_g, 4)) * cs)
                h = ts_add(h, {(ck, "c", L_): [P.scale(Fr(1, 2)), P.scale(-1), P]})   # (1/2 + L), L = log3 - log2
            # - (1/2 - L) V_{+a}(p1) (d_+^a c)(p2)
            for L_, c in Vbis(0, ad).items():
                P = (pbis_up(2, 0, ad) * c * oms).scale(Q2(0, 0, 0, Fr(sign_g, 4)) * cs)
                h = ts_add(h, {(ck, L_, "c"): [P.scale(Fr(-1, 2)), P.scale(-1), P]})
        ckw, csw = colour_key("W", ["x", "o1", "k"], "Wb", ["y", "k", "o2"])
        for L_, c in Pac0_op()("F", P1VEC).items():
            P = (c * oms * oms).scale(Q2(0, 0, 0, sign_WW) * csw)
            h = ts_add(h, {(ckw, L_, "phib"): [Poly(), P.scale(-1), P]})
        return h
    Theta_split = at_s(Theta_t, 1)
    diff = ts_add(Theta_t, Theta_split, -1)
    # s_1(t) - s_1^split = Q h(t).  The article's Theta = -J s_1 and Theta_t = Theta_split + Q H(t):
    #   J odd (|J| = |O| = 1, as in eq:source-scale-L-def):  H = J h  <=>  h = +H/J  (Q(J h) = -J Q h)
    #   J treated as even:                                 h = -H/J
    variants = {
        "h = +H_printed/J (J odd, the article's own definition)": (1, 1),
        "h = -H_printed/J (J treated as even)": (-1, -1),
        "h with gauge part -H_printed/J and W Wbar part +H_printed/J (corrected, J odd)": (1, -1),
    }
    for name, (sWW, sg) in variants.items():
        QH = Q2site(H(sWW, sg))
        out[f"s_1(t) - s_1^split == Q h(t): {name}"] = {
            "symmetrised, su2_2+2+1": numeric_equal(diff, QH, CDS[0], "Rb", "R")[0],
            "symmetrised, su2_3+3+3": numeric_equal(diff, QH, CDS[1], "Rb", "R")[0],
            "exact (unsymmetrised two-site)": ts_iszero(ts_add(diff, QH, -1)),
        }
    # eq:amp-S1..S5 at Q_std (s = 0): graph sums by (cut line, vertex pair)
    return out


def main():
    pairs = [(a, b) for a in BPS for b in BPS] if len(sys.argv) < 3 else [(sys.argv[1], sys.argv[2])]
    summ = {}
    for X, Y in pairs:
        rec = run_pair(X, Y)
        Theta_t = rec.pop("_Theta_t")
        if (X, Y) == ("phib", "psihat"):
            rec["konishi_extras"] = konishi_extras(Theta_t)
        (OUT / f"{X}__{Y}.json").write_text(json.dumps(rec, indent=1, default=str))
        summ[f"{X},{Y}"] = {f: rec["families"][f]["checks"] for f in rec["families"]}
        if "konishi_extras" in rec:
            summ[f"{X},{Y}"]["konishi_extras"] = rec["konishi_extras"]
        print(X, Y, rec["seconds"], "s", json.dumps(summ[f"{X},{Y}"]), flush=True)
        INT.save()
    if len(pairs) > 1:
        (HERE / "out" / "allpairs_summary.json").write_text(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
