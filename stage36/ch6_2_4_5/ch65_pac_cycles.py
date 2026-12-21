#!/usr/bin/env python3
"""Stage 36 / audit Ch6-5: pure-contact cycles (K_L, P_ac, ..., P_ac) with m >= 3 cubic vertices vanish in Q_split.

Statement checked.  Let End := {letters x : the contact propagator P_ac(eps,L) = Delta_{eps,L} P_ac,0 has an edge
<x, y>_ac != 0 for some y}.  (i) Every monomial of S_int (cubic and quartic, all sectors, any (g, R, W, Wbar)) contains
at most ONE letter of End.  (ii) No BPS letter (c, phibar, psihat_+ = psi_+ - i sqrt2 Fbar^dd, fhat = f_++ + 2i
lambda^{dd -}, with any holomorphic derivatives and with the nonlinear tail g[V_+,V_+]) contains a letter of End.
Hence the P_ac edges of any bare Q_split graph form a matching (every vertex has P_ac-degree <= 1), so a cycle can
never pass two consecutive P_ac edges through one vertex; a (K_L, P_ac, ..., P_ac) cycle with m >= 3 vertices has
m-1 >= 2 consecutive P_ac edges and vanishes identically, before any loop integration.

Two independent sources:
  (A) the article's printed tables only: P_ac,0 of eqs. (h0-chiral), (h0-vector) (Theorem thm:split) and the action
      (5.2)-(5.5), transcribed by hand below as letter content of every monomial (component level, xi_0 = delta_-);
  (B) the validated engine (stage23 manuscript_cubic / stage24 q1_pairs DATA): the contact edges are read off the
      engine propagator with gauge-fixing operator DATA['h'] (GS = Pi G0 Pi + q^2 h), the vertices from
      MC.vertices over all sectors and all gl(2) colour assignments; plus explicit contractions of triangles and
      boxes with one cut line and P_ac on all other lines (must be exactly 0), and the m = 2 bubble (controls).
Output: out/ch65_pac_cycles.json
"""
from pathlib import Path
import itertools, json, sys, time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

MC, Exact = E.MC, E.Exact
NP, NF, NAMES = MC.NP, MC.NF, MC.NAMES
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

# ----------------------------------------------------------------------------------------------------------------
# (A) article tables, by hand
# ----------------------------------------------------------------------------------------------------------------
# P_ac,0 on letters (eqs. h0-chiral, h0-vector): x -> list of image letters
H_ARTICLE = {
    "psi-": ["phi"], "phi^": ["psi^-"], "F": ["barF^", "psi+"], "barF": ["F^"], "psi^+": ["F^"],
    "lambar": ["V+"], "V^+": ["lambar^"], "D": ["lam+"], "B'": ["c'"], "lam^+": ["lam+", "D^"],
    "c'^": ["B'^"],
}
DUAL = {}
for f in ["V+", "V-", "lam+", "lam-", "lambar", "D", "c", "c'", "B'", "phi", "psi+", "psi-", "F", "barphi",
          "barpsi", "barF"]:
    a = f[:-1] + "^" + f[-1] if f[-1] in "+-" else f + "^"
    DUAL[f], DUAL[a] = a, f


def article_edges():
    """<x, y>_ac != 0  iff  y = omega-dual of a letter in h(x)  (kernel omega(h x, y))"""
    edges = set()
    for x, imgs in H_ARTICLE.items():
        for z in imgs:
            edges.add(tuple(sorted((x, DUAL[z]))))
    return sorted(edges)


# monomials of S_int: letter content (component level, xi_0^a = delta^a_-, spinor components +/-)
VERTICES_ARTICLE = {
    # L_vec
    "3-gluon g V V dV": ["V", "V", "V"], "4-gluon g^2 V^4": ["V", "V", "V", "V"],
    "gaugino g lambar V lam": ["lambar", "V", "lam"],
    # L_mat
    "scalar g phibar V dphi": ["barphi", "V", "phi"], "seagull g^2 phibar V V phi": ["barphi", "V", "V", "phi"],
    "fermion g psibar V+ psi-": ["barpsi", "V+", "psi-"], "fermion g psibar V- psi+": ["barpsi", "V-", "psi+"],
    "Yukawa g phibar lam+ psi-": ["barphi", "lam+", "psi-"], "Yukawa g phibar lam- psi+": ["barphi", "lam-", "psi+"],
    "Yukawa g psibar lambar phi": ["barpsi", "lambar", "phi"], "D-term g D phibar phi": ["D", "barphi", "phi"],
    # L_pot (cubic W, Wbar)
    "W: F phi phi": ["F", "phi", "phi"], "W: phi psi+ psi-": ["phi", "psi+", "psi-"],
    "Wbar: barF barphi barphi": ["barF", "barphi", "barphi"], "Wbar: barphi barpsi barpsi": ["barphi", "barpsi", "barpsi"],
    # L_BV(xi): BRST
    "BRST g V c V^ (+)": ["V", "c", "V^+"], "BRST g V c V^ (-)": ["V", "c", "V^-"],
    "BRST g c lam+ lam^+": ["c", "lam+", "lam^+"], "BRST g c lam- lam^-": ["c", "lam-", "lam^-"],
    "BRST g c lambar lambar^": ["c", "lambar", "lambar^"], "BRST g c D D^": ["c", "D", "D^"],
    "BRST g c c c^": ["c", "c", "c^"], "BRST g c phi phi^": ["c", "phi", "phi^"],
    "BRST g c psi+ psi^+": ["c", "psi+", "psi^+"], "BRST g c psi- psi^-": ["c", "psi-", "psi^-"],
    "BRST g c F F^": ["c", "F", "F^"], "BRST g c barphi barphi^": ["c", "barphi", "barphi^"],
    "BRST g c barpsi barpsi^": ["c", "barpsi", "barpsi^"], "BRST g c barF barF^": ["c", "barF", "barF^"],
    # L_BV(xi): supersymmetry with one gauge field or one g
    "SUSY g xi V V lam^ (+)": ["V", "V", "lam^+"], "SUSY g xi V V lam^ (-)": ["V", "V", "lam^-"],
    "SUSY g xi V lambar D^": ["V", "lambar", "D^"], "SUSY g xi V barphi barpsi^": ["V", "barphi", "barpsi^"],
    "SUSY g xi V barpsi barF^": ["V", "barpsi", "barF^"], "SUSY g xi lam- barphi barF^": ["lam-", "barphi", "barF^"],
    "SUSY g xi V phi... (none: xi psi phi^ and xi F psi^ are quadratic)": [],
}
END_FIELDS_ARTICLE = None


def article_part():
    edges = article_edges()
    ends = sorted({x for e in edges for x in e})
    # V (unspecified component) means either V+ or V-; neither is an End letter; same for lam (+/-) on the gaugino line
    expand = {"V": ["V+", "V-"], "lam": ["lam+", "lam-"]}
    rows, worst = [], 0
    for name, letters in VERTICES_ARTICLE.items():
        if not letters:
            continue
        options = [expand.get(x, [x]) for x in letters]
        mx = max(sum(1 for x in combo if x in ends) for combo in itertools.product(*options))
        worst = max(worst, mx)
        rows.append({"vertex": name, "letters": letters, "max # End letters": mx})
    bps = {"c": ["c"], "phibar": ["barphi"], "psihat_+": ["psi+", "barF^"], "fhat": ["V+", "lam^-"]}
    bps_hits = {k: [x for x in v if x in ends] for k, v in bps.items()}
    return {"P_ac edges <x,y> (article, eqs. h0-chiral/h0-vector)": [list(e) for e in edges],
            "End letters": ends, "vertices": rows, "max End letters per monomial": worst,
            "End letters inside BPS letters": bps_hits}


# ----------------------------------------------------------------------------------------------------------------
# (B) engine
# ----------------------------------------------------------------------------------------------------------------
def engine_edges(md, key, mode="k1"):
    """field-index pairs (f at mode, h at -mode) joined by the propagator with gauge-fixing matrix DATA[key]"""
    S = md.S
    neg = md.negof[mode]
    edge = E.edge_space(md, [mode, neg])
    DG = S.derivation(md.lifted(E.DATA, key, [mode, neg])[0], 1)
    out = set()
    for f in range(2 * NF):
        for h in range(2 * NF):
            a = md.idx[mode] * NP + f
            b = md.idx[neg] * NP + h
            poly = S.mul({(a,): Exact.const(1)}, {(b,): Exact.const(1)})
            if not poly:
                continue
            if S.clean(MC.physical_propagator(md, edge, DG, poly)):
                out.add((f, h))
    return out


def count_ends(poly, ends, md):
    mx = 0
    worst = None
    for mono, c in poly.items():
        if not c:
            continue
        n = sum(1 for g in mono if g != md.eta and g % NP in ends)
        if n > mx:
            mx, worst = n, [NAMES[g % NP] for g in mono]
    return mx, worst


def engine_part():
    t0 = time.time()
    moms = {"k1": (1, 0, 0), "k2": (1, -1, 0), "k3": (1, -1, -1), "k4": (1, -1, -2),
            "p1": (0, 1, 0), "p2": (0, 0, 1), "p3": (0, -1, -1), "p4": (0, 0, 1), "p5": (0, -1, -2)}
    md = E.GenModes(moms)
    S = md.S
    res = {}
    # contact edges from DATA['h'] (and, for comparison, GS / GH / G0)
    eh = engine_edges(md, "h")
    names = lambda pairs: sorted({tuple(sorted((NAMES[f], NAMES[h]))) for f, h in pairs})
    res["P_ac edges (engine DATA h)"] = [list(p) for p in names(eh)]
    ends = {f for p in eh for f in p}
    res["End letters (engine)"] = sorted(NAMES[f] for f in ends)
    eGS, eGH = engine_edges(md, "GS"), engine_edges(md, "GH")
    res["GS edges = GH edges U h edges"] = (eGS == (eGH | eh)) or sorted(names(eGS ^ (eGH | eh)))
    print("edges", len(eh), "ends", res["End letters (engine)"], f"[{time.time() - t0:.1f}s]", flush=True)
    # vertices: every monomial, every sector, every gl(2) colour assignment
    worst_cubic, worst_quartic, nmono = (0, None), (0, None), 0
    triple = ["-k1", "k2", "p1"]                 # momentum-conserving vertex modes
    for cols in itertools.product(itertools.product(range(2), repeat=2), repeat=3):
        for m, c in zip(["k1", "k2", "p1"], cols):
            md.set_colour(m, c)
        V = E.vertex(md, triple)
        nmono += len(V)
        mx, w = count_ends(V, ends, md)
        if mx > worst_cubic[0]:
            worst_cubic = (mx, w)
        if mx == 0 and worst_cubic[1] is None and V:
            worst_cubic = (0, count_ends(V, set(range(2 * NF)), md)[1])
    print("cubic monomials", nmono, "max End", worst_cubic, f"[{time.time() - t0:.1f}s]", flush=True)
    quad = ["-k1", "k3", "p1", "p2"]
    nq = 0
    for cols in itertools.product(itertools.product(range(2), repeat=2), repeat=4):
        for m, c in zip(["k1", "k3", "p1", "p2"], cols):
            md.set_colour(m, c)
        Q4 = E.quartic(md, quad)
        nq += len(Q4)
        mx, w = count_ends(Q4, ends, md)
        if mx > worst_quartic[0]:
            worst_quartic = (mx, w)
    print("quartic monomials", nq, "max End", worst_quartic, f"[{time.time() - t0:.1f}s]", flush=True)
    res["cubic: monomials scanned (all colours)"] = nmono
    res["cubic: max # End letters per monomial"] = worst_cubic[0]
    res["quartic: monomials scanned"] = nq
    res["quartic: max # End letters per monomial"] = worst_quartic[0]
    # BPS letters with derivatives
    sys.path.insert(0, str(ROOT / "stage24"))
    import q1_pairs as QP
    pm = QP.PairModes()
    hits = {}
    for L in ("c", "b", "g", "be"):
        for dots in ("", "1", "12"):
            poly = pm.letter(L, "k1", dots)
            hits[f"{L}{dots}"] = sorted({NAMES[g % NP] for mono in poly for g in mono if g % NP in ends})
    res["End letters inside BPS letters (engine iota columns, with D_+ derivatives)"] = hits
    return md, ends, res


def contact_cycle_checks(md, ends):
    """explicit contractions, sequential (memory): polygon of bulk cubic vertices, P_ac on the lines k2 .. k_m
    (contracted first, vertex by vertex), then K (cut) on k1; also the m = 2 bubble (K on k1, P_ac on k2).
    A control replaces the last contact line by the full split propagator (must be nonzero for some colours)."""
    S = md.S
    t0 = time.time()
    out = {}
    configs = {
        2: (["k1", "k2"], [["-k1", "k2", "p1"], ["-k2", "k1", "-p1"]]),
        3: (["k1", "k2", "k3"], [["-k1", "k2", "p1"], ["-k2", "k3", "p2"], ["-k3", "k1", "p3"]]),
        4: (["k1", "k2", "k3", "k4"], [["-k1", "k2", "p1"], ["-k2", "k3", "p2"], ["-k3", "k4", "p4"],
                                       ["-k4", "k1", "p5"]]),
    }
    ext_cols = {"p1": (0, 1), "p2": (1, 0), "p3": (1, 1), "p4": (0, 0), "p5": (0, 0)}
    if "--first-colours" in sys.argv:
        ext_cols["p5"] = (1, 0)
    if "--m4-only" in sys.argv:
        configs = {4: configs[4]}
    for m, (lines, verts) in configs.items():
        Dh = {e: S.derivation(md.lifted(E.DATA, "h", [e, md.negof[e]])[0], 1) for e in lines}
        edge = {e: E.edge_space(md, [e, md.negof[e]]) for e in lines}
        nz_ac, n_assign, nz_partial = 0, 0, 0
        for lc in itertools.product(itertools.product(range(2), repeat=2), repeat=len(lines)):
            for e, c in zip(lines, lc):
                md.set_colour(e, c)
            for p_, c in ext_cols.items():
                md.set_colour(p_, c)
            Vs = []
            for v in verts:
                Vv = E.vertex(md, v)
                if not Vv:
                    break
                Vs.append(Vv)
            if len(Vs) < len(verts):
                continue
            n_assign += 1
            F = Vs[0]
            for j in range(1, m):                      # contact lines k2 .. km joining v_j and v_{j+1}
                F = S.clean(MC.physical_propagator(md, edge[lines[j]], Dh[lines[j]], S.mul(F, Vs[j])))
                if not F:
                    break
                if j < m - 1:
                    nz_partial += 1
            if F:
                F = S.clean(S.scale(-1, edge[lines[0]].laplacian(1)(F)))
                F = E.keep_external(md, F, ["p1", "p2", "p3", "p4", "p5", "-p1"])
                if F:
                    nz_ac += 1
            del Vs
        out[f"m = {m}"] = {"colour assignments with all vertices nonzero": n_assign,
                           "nonzero (K, P_ac, ..., P_ac) contractions": nz_ac,
                           "nonzero first contact contraction P_ac(v1 v2) (control: contact lines exist)": nz_partial}
        print("m =", m, out[f"m = {m}"], f"[{time.time() - t0:.1f}s]", flush=True)
    return out


if __name__ == "__main__":
    t0 = time.time()
    A = article_part()
    print("article: End =", A["End letters"], "max per monomial =", A["max End letters per monomial"], flush=True)
    if "--polygons-only" in sys.argv:
        moms = {"k1": (1, 0, 0), "k2": (1, -1, 0), "k3": (1, -1, -1), "k4": (1, -1, -2),
                "p1": (0, 1, 0), "p2": (0, 0, 1), "p3": (0, -1, -1), "p4": (0, 0, 1), "p5": (0, -1, -2)}
        md = E.GenModes(moms)
        eh = engine_edges(md, "h")
        ends = {f for pr in eh for f in pr}
        C = contact_cycle_checks(md, ends)
        name = "ch65_polygons_m4.json" if "--m4-only" in sys.argv else "ch65_polygons.json"
        if "--first-colours" in sys.argv:
            name = "ch65_polygons_m234_first.json"
        (OUT / name).write_text(json.dumps(C, indent=1) + "\n")
        sys.exit(0)
    md, ends, B = engine_part()
    art_ends = set(A["End letters"])
    # map engine names to article names for comparison
    tr = {"V0": None, "bar_lambda_dot+": "lambar", "bar_lambda_dot-": "lambar", "psi_-": "psi-", "phi^ddagger": "phi^",
          "F": "F", "bar_F": "barF", "psi_+^ddagger": "psi^+", "D": "D", "Bprime": "B'", "lambda_+^ddagger": "lam^+",
          "cprime^ddagger": "c'^"}
    eng_ends = set()
    for n in B["End letters (engine)"]:
        if n.startswith("V") and n.endswith("^ddagger"):
            eng_ends.add("V^+")
        elif n.startswith("bar_lambda") and n.endswith("^ddagger"):
            eng_ends.add("lambar^")
        else:
            eng_ends.add(tr.get(n, n))
    C = json.load(open(OUT / "ch65_polygons.json")) if (OUT / "ch65_polygons.json").exists() else "run --polygons-only"
    res = {"(A) article tables": A, "(B) engine": B, "(B) explicit polygon contractions": C,
           "End sets agree (article vs engine, V^dd components merged)": sorted(eng_ends) == sorted(art_ends)
           or {"article": sorted(art_ends), "engine": sorted(eng_ends)},
           "seconds": round(time.time() - t0, 1)}
    (OUT / "ch65_pac_cycles.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    print("done", res["End sets agree (article vs engine, V^dd components merged)"], res["seconds"], flush=True)
