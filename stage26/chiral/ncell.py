#!/usr/bin/env python3
"""Stage 26 (chiral): exact all-order comparison by densities on the fan cells (general model, symbolic colour).

Every DR term of every family is  int_0^1 ds int_{Delta_{n-1}} P(x, s) exp(sum_i x_i L_i)  with each node L_i one of the
four corner exponents  i(th1.q0 + th2.q1),  (q0, q1) in {(b,c), (c,b), (0,b+c), (b+c,0)}  (b, c: the two external
holomorphic momenta).  Grouping the Feynman parameters by corner, y_k = sum_{i in I_k} x_i, the fibre integrals are
Dirichlet integrals,
    int_fibre prod_i x_i^{a_i} = prod_k y_k^{|a_k| + |I_k| - 1} prod_{i in I_k} a_i! / (|a_k| + |I_k| - 1)!,
so each term is  int over the cell T1 = conv{(b,c),(0,b+c),(b+c,0)} or T2 = conv{(c,b),(0,b+c),(b+c,0)} of a polynomial
density times the exponential, or a point mass at a corner.  The heat-kernel side is a polynomial density on the same
cells.  If, for every normal-form colour network and letter monomial, the DR and HK densities agree as polynomials
(in the cell coordinates, theta, b, c), the generating functions agree identically in theta: every derivative pattern.
Everything is exact (sympy), symbolic in theta and in the momenta.
Usage: python3 ncell.py ["X Y" ...]   -> ncell_gen.json
"""
import ast, gc, json, sys, time
from collections import defaultdict
from math import factorial
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "stage25"))
import dpost as DP
import analyze as AN
import ccompare as CC
import gcompare as GC
import ntaylor as NT

B, C = AN.bp, AN.cp
YC, YZ, YW = sp.symbols("yC yZ yW")       # barycentric coordinates on a cell: corner (q0,q1)=(b,c) or (c,b); (0,b+c); (b+c,0)
CORNER = {(1, 0, 0, 1): ("T1", "C"), (0, 1, 1, 0): ("T2", "C"), (0, 0, 1, 1): (None, "Z"), (1, 1, 0, 0): (None, "W")}


def corner_of(L):
    L = sp.expand(L / sp.I)
    t = []
    for v in (DP.al, DP.be):
        t += [sp.expand(L.coeff(v[0]).coeff(B[0])), sp.expand(L.coeff(v[0]).coeff(C[0]))]
    assert all(x in (0, 1) for x in t), t
    key = tuple(int(x) for x in t)
    # consistency: the same node with the other components
    chk = sp.expand(L - sum(v[j] * (t[2 * k] * B[j] + t[2 * k + 1] * C[j]) for k, v in enumerate((DP.al, DP.be)) for j in range(2)))
    assert chk == 0, L
    return CORNER[key]


def lettermono(expr):
    """split a polynomial into {letter monomial: coefficient}"""
    out = defaultdict(int)
    if expr == 0:
        return out
    for m, c in sp.Poly(expr, *NT.LETTERS).terms():
        out[m] += c
    return out


def dr_densities(model, X, Y, chans, *, prefactors=None):
    """{(network, letters, cell): density polynomial}; cell in T1, T2 (density in yC, yW, with yZ = 1 - yC - yW) or
    P1, P2 (point mass at the corner (b,c) or (c,b); 'density' = weight)"""
    acc = defaultdict(int)
    for code in chans:
        if prefactors is None:
            data = NT.load_channel(model, X, Y, code)
            ext = data["externals"]
            pre = DP.prefactors(data, list(data["results"].keys()))
            del data
        else:
            ext, pre = prefactors(code)
        for (ck, sig), P in pre.items():
            if P == 0 or (ck[1] and any(set(p) & {"A", "B"} for p in ck[1])):
                continue
            n = sig[0]
            nets = []
            for c0, facl in GC.from_engine_key(ck):
                c = GC.canon(facl)
                if c is None:
                    continue
                for bk, coef in GC.reduce(*c).items():
                    nets.append((bk, c0 * coef))
            if not nets:
                continue
            labels = [corner_of(L) for L in DP.nodes(sig)]
            cells = {t for t, _ in labels if t}
            assert len(cells) == 1, labels
            cell = cells.pop()
            groups = defaultdict(list)
            for i, (_, k) in enumerate(labels):
                groups[k].append(i)
            e = GC._onshell(P, ext)
            e = DP.s_integral(e) if e.has(DP.s_) else e
            poly = sp.Poly(e, *DP.xs[:n])
            yv = {"C": YC, "Z": YZ, "W": YW}
            dens = 0
            for a, coef in poly.terms():
                f = sp.Integer(1)
                for k, idx in groups.items():
                    ak = sum(a[i] for i in idx)
                    num = 1
                    for i in idx:
                        num *= factorial(a[i])
                    f *= yv[k] ** (ak + len(idx) - 1) * sp.Rational(num, factorial(ak + len(idx) - 1))
                dens += coef * f
            if set(groups) == {"C"}:                       # point mass at the corner
                cell = "P1" if cell == "T1" else "P2"
            else:
                assert set(groups) == {"C", "Z", "W"}, groups
            dens = sp.expand(dens.subs(YZ, 1 - YC - YW))
            for lk, cv in lettermono(dens).items():
                for bk, cf in nets:
                    acc[(bk, lk, cell)] += cf * cv
        del pre
        gc.collect()
    return acc


def hk_densities(X, Y, chans, species):
    acc = defaultdict(int)
    pre_in = sp.Integer(1)
    for k in (X.split(":")[0], Y.split(":")[0]):
        if k == "f":
            pre_in *= sp.I / 2
    lbX = int(X[2]) if X.startswith("lb") else None
    lbY = int(Y[2]) if Y.startswith("lb") else None
    terms = GC.hk_networks("c" if lbX is not None else X, "c" if lbY is not None else Y)
    if X == "f" and Y == "f":
        terms += GC.hk_networks_ff_matter(species)
    for code in chans:
        ext = code.split(".")
        for coef, facs, E1, E2 in terms:
            e1, e2 = E1.split(":")[0], E2.split(":")[0]
            for assign in ((0, 1), (1, 0)):
                legE = {assign[0]: e1, assign[1]: e2}
                if not all(CC._field_matches(legE[l], ext[l]) for l in (0, 1)):
                    continue
                if any(":" in E and not ext[l].endswith(E.split(":")[1]) for l, E in ((assign[0], E1), (assign[1], E2))):
                    continue
                ren = {"K1": "C" if assign[0] == 0 else "D", "K2": "D" if assign[1] == 1 else "C"}
                c = GC.canon([tuple(ren.get(x, x) for x in f) for f in facs])
                if c is None:
                    continue
                U = B if assign[0] == 0 else C
                Vv = C if assign[1] == 1 else B
                cell = "T1" if assign == (0, 1) else "T2"
                sign = (-1) ** (CC.PAR[e1] * CC.PAR[e2]) if assign == (1, 0) else 1
                eps = U[0] * Vv[1] - U[1] * Vv[0]
                lett = sp.Integer(1)
                for site, E in ((assign[0], e1), (assign[1], e2)):
                    lett *= {"c": CC.cc[site], "phib": CC.PB[site], "Psi": CC.PS[site], "f": -2 * sp.I * CC.FF[site]}[E]
                UV = (U[0] + Vv[0], U[1] + Vv[1])
                extra = sp.Integer(1)
                # y1 <-> corner (U, Vv) = C, y2 <-> (0, UV) = Z, y3 <-> (UV, 0) = W
                if lbX is not None:
                    extra *= sp.I / 2 * (YC * U[lbX] + YW * UV[lbX])
                if lbY is not None:
                    extra *= sp.I / 2 * (YC * Vv[lbY] + YZ * UV[lbY])
                dens = sp.expand((coef * sp.Rational(-1, 2) * eps * lett * sign * pre_in * extra).subs(YZ, 1 - YC - YW))
                for lk, cv in lettermono(dens).items():
                    for bk, cf in GC.reduce(*c).items():
                        acc[(bk, lk, cell)] += cf * cv
    return acc


# ------------------------------------------------------------------------------------------------ integration by parts
# With theta1 = theta2 + delta the exponent on a cell is  E = i theta2.(b+c) + yC i delta.p + yW i delta.q
# (p = b on T1, c on T2; q = b + c), so Dp := delta.p = -i d_C E and Dq := delta.q = -i d_W E.  Factors of Dp, Dq in a
# density are integrated by parts on the cell; the boundary terms are densities on the edges (parameter t) and, after
# integration by parts along each edge in its own direction, point masses at the corners.  The result is the canonical
# form: delta-free cell densities, edge densities in the transverse component, corner polynomials.  theta2 is a spectator.
D1, D2, DP_, DQ_, DR_, DB_, T = sp.symbols("d1 d2 Dp Dq Dr Db t")


def _split(expr, gens):
    out = defaultdict(int)
    expr = sp.expand(expr)
    if expr == 0:
        return out
    for m, c in sp.Poly(expr, *gens).terms():
        out[m] += c
    return out


def _cell_vectors(cell):
    p = B if cell == "T1" else C
    q = (B[0] + C[0], B[1] + C[1])
    return p, q


def _to_DpDq(expr, cell):
    """theta1 -> theta2 + delta, delta_a in terms of Dp = delta.p, Dq = delta.q"""
    p, q = _cell_vectors(cell)
    Dt = p[0] * q[1] - p[1] * q[0]
    e = expr.subs({DP.al[0]: DP.be[0] + D1, DP.al[1]: DP.be[1] + D2}, simultaneous=True)
    e = e.subs({D1: (q[1] * DP_ - p[1] * DQ_) / Dt, D2: (-q[0] * DP_ + p[0] * DQ_) / Dt}, simultaneous=True)
    return sp.expand(e)


def _delta_poly(expr):
    """{(i, j): coefficient} for Dp^i Dq^j"""
    out = defaultdict(int)
    for m, c in _split(sp.together(expr) if False else expr, [DP_, DQ_]).items():
        out[m] += c
    return out


def _corner_canon(expr, cell):
    """corner polynomial in (Dp, Dq) of a cell -> polynomial in the components d1, d2 of delta (cell independent)"""
    p, q = _cell_vectors(cell)
    return sp.expand(expr.subs({DP_: D1 * p[0] + D2 * p[1], DQ_: D1 * q[0] + D2 * q[1]}, simultaneous=True))


def ibp_cell(rho, cell, canon):
    """add the canonical form of the cell density rho (in yC, yW, theta) to canon"""
    two = _delta_poly(_to_DpDq(rho, cell))
    eCW, eZW, eCZ = defaultdict(int), defaultdict(int), defaultdict(int)
    while any(sum(k) > 0 and v != 0 for k, v in two.items()):
        k = max((k for k, v in two.items() if sum(k) > 0 and v != 0), key=sum)
        g = two.pop(k)
        i, j = k
        if i >= 1:
            k2 = (i - 1, j)
            two[k2] += sp.I * sp.diff(g, YC)
            eCW[k2] += -sp.I * g.subs({YC: T, YW: 1 - T}, simultaneous=True)
            eZW[k2] += sp.I * g.subs({YC: 0, YW: T}, simultaneous=True)
        else:
            k2 = (0, j - 1)
            two[k2] += sp.I * sp.diff(g, YW)
            eCW[k2] += -sp.I * g.subs({YC: T, YW: 1 - T}, simultaneous=True)
            eCZ[k2] += sp.I * g.subs({YC: T, YW: 0}, simultaneous=True)
    canon[("2D", cell)] += sp.expand(two.get((0, 0), 0))
    corner = defaultdict(int)
    # edge C-Z (t = yC): dE/dt = i Dp; transverse Dq
    _ibp_edge(eCZ, lambda i, j: i, lambda k: (k[0] - 1, k[1]), ("C", "Z"), ("eCZ", cell), canon, corner, cell)
    # edge Z-W (t = yW): dE/dt = i Dq; transverse Dp, made cell independent below
    zw = defaultdict(int)
    for k, h in eZW.items():
        zw[k] += h
    if cell == "T2":                      # Dp(T2) = delta.c = Dq - delta.b
        new = defaultdict(int)
        for (i, j), h in zw.items():
            for (a, bq), cc in _split(sp.expand((DQ_ - DB_) ** i * DQ_ ** j), [DB_, DQ_]).items():
                new[(a, bq)] += cc * h
        zw = new
    else:
        zw = defaultdict(int, {k: v for k, v in zw.items()})          # Dp(T1) = delta.b = Db
    _ibp_edge(zw, lambda i, j: j, lambda k: (k[0], k[1] - 1), ("W", "Z"), ("eZW", "shared"), canon, corner, cell,
              transverse=DB_)
    # edge C-W (t = yC, yW = 1 - t): dE/dt = i (Dp - Dq) = i Dr; transverse Dq
    cw = defaultdict(int)
    for (i, j), h in eCW.items():
        for (r, jj), cc in _split(sp.expand((DR_ + DQ_) ** i * DQ_ ** j), [DR_, DQ_]).items():
            cw[(r, jj)] += cc * h
    _ibp_edge(cw, lambda i, j: i, lambda k: (k[0] - 1, k[1]), ("C", "W"), ("eCW", cell), canon, corner, cell, dr=True)
    for name, poly in corner.items():
        canon[("corner", name)] += poly


def _ibp_edge(edge, deg, lower, ends, key, canon, corner, cell, transverse=None, dr=False):
    """edge densities {(i, j): h(t)}; deg(i, j) = power of the edge-direction variable; the end at t = 1 is ends[0]"""
    p, q = _cell_vectors(cell)
    cname = lambda e: ("C1" if cell == "T1" else "C2") if e == "C" else e
    while any(deg(*k) > 0 and v != 0 for k, v in edge.items()):
        k = max((k for k, v in edge.items() if deg(*k) > 0 and v != 0), key=lambda k: deg(*k))
        h = edge.pop(k)
        k2 = lower(k)
        edge[k2] += sp.I * sp.diff(h, T)
        for e, tv, sg in ((ends[0], 1, -1), (ends[1], 0, 1)):
            val = sg * sp.I * h.subs(T, tv)
            mono = _mono(k2, cell, transverse, dr)
            corner[cname(e)] += sp.expand(_corner_canon(val * mono, cell) if transverse is None else
                                          (val * mono).subs({DB_: D1 * B[0] + D2 * B[1], DQ_: D1 * (B[0] + C[0]) + D2 * (B[1] + C[1])}, simultaneous=True))
    for k, h in edge.items():
        if h != 0:
            canon[key] += sp.expand(h * _mono(k, cell, transverse, dr))


def _mono(k, cell, transverse, dr):
    i, j = k
    if transverse is not None:            # edge Z-W: (Db, Dq)
        return transverse ** i * DQ_ ** j
    if dr:                                # edge C-W: (Dr, Dq), Dr = Dp - Dq
        return (DP_ - DQ_) ** i * DQ_ ** j
    return DP_ ** i * DQ_ ** j


def canonical(acc):
    """{(network, letters): {piece: expr}} from {(network, letters, cell): density}"""
    out = defaultdict(lambda: defaultdict(int))
    for (bk, lk, cell), rho in acc.items():
        rho = sp.expand(rho)
        if rho == 0:
            continue
        canon = out[(bk, lk)]
        if cell in ("P1", "P2"):
            p = "T1" if cell == "P1" else "T2"
            e = sp.expand(rho.subs({DP.al[0]: DP.be[0] + D1, DP.al[1]: DP.be[1] + D2}, simultaneous=True))
            canon[("corner", "C1" if cell == "P1" else "C2")] += e
        else:
            ibp_cell(rho, cell, canon)
    return out


def compare(model, X, Y, chans, species, *, prefactors=None):
    dr = dr_densities(model, X, Y, chans, prefactors=prefactors)
    hk_chans = sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans})
    hk = hk_densities(X, Y, hk_chans, species)
    res = {}
    # pointwise test first; the canonical (integrated-by-parts) form only where the densities differ
    for key in set(dr) | set(hk):
        d = sp.expand(dr.get(key, 0) - hk.get(key, 0))
        res[str(key)] = dict(pointwise_equal=(d == 0), HK_zero=(sp.expand(hk.get(key, 0)) == 0),
                             theta_dependent=bool(sp.expand(dr.get(key, 0)).has(*DP.al, *DP.be)))
    bad = {(k[0], k[1]) for k in set(dr) | set(hk) if not res[str(k)]["pointwise_equal"]}
    cdr = canonical({k: v for k, v in dr.items() if (k[0], k[1]) in bad})
    chk = canonical({k: v for k, v in hk.items() if (k[0], k[1]) in bad})
    canon_ok = {}
    for nk in bad:
        pieces = set(cdr.get(nk, {})) | set(chk.get(nk, {}))
        diffs = {}
        for pc in pieces:
            d = sp.expand(sp.numer(sp.together(cdr.get(nk, {}).get(pc, 0) - chk.get(nk, {}).get(pc, 0))))
            if d != 0:
                diffs[str(pc)] = str(d)[:300]
        canon_ok[str(nk)] = dict(equal=not diffs, pieces=sorted(map(str, pieces)), differ=diffs)
    for k in res:
        nk = str(ast.literal_eval(k)[:2])
        res[k]["equal"] = res[k]["pointwise_equal"] or canon_ok.get(nk, {}).get("equal", False)
        if not res[k]["pointwise_equal"]:
            res[k]["canonical"] = canon_ok.get(nk)
    return res


if __name__ == "__main__":
    FAMS = NT.fams("P")
    names = sys.argv[1:] or list(FAMS)
    p = HERE / "ncell_gen.json"
    old = json.load(open(p)) if p.exists() else {}
    for name in names:
        X, Y, chans = FAMS[name]
        chans = NT.with_ghost_channels(chans)
        t0 = time.time()
        res = compare("gen", X, Y, chans, ["P"])
        ok = all(v["equal"] for v in res.values())
        nz = sum(1 for v in res.values() if not v["HK_zero"])
        old[name] = dict(all_equal=ok, channels=chans, entries=res)
        print(f"{X:7s} {Y:7s} exact, all orders (cell densities): equal: {ok}   ({len(res)} network x letter x cell entries,"
              f" {nz} nonzero on the HK side; {time.time() - t0:.0f}s)", flush=True)
        for k, v in res.items():
            if not v["pointwise_equal"]:
                print("      ", "EQUAL after integration by parts" if v["equal"] else "DIFFER", k[:120],
                      "" if v["equal"] else v["canonical"]["differ"], flush=True)
        json.dump(old, open(p, "w"), indent=1)
        gc.collect()
