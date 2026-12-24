#!/usr/bin/env python3
"""Stage 36 / audit Ch6-4: order-g^3 graphs with one external gauge field V in the standard gauge G0 on the letter
pairs (c, fhat) and (fhat, fhat), and the exact primitive of their non-covariant part.

Object (as stage24/covd_check.py and stage35/covd_pairs.py, whose planar set-up and Feynman rules are reused): the
adjacent letters X(k1) Y(-k_last) of a single-trace word, one inner colour face B, outputs E (p1), E' (p2) projected on
letters by pi, and V_mu (p3) raw, in the three boundary positions left (V E E'), middle (E V E'), right (E E' V).
Graphs of order g^3: boxes (three cubic vertices), triangles with a quartic vertex, and the triangles of the quadratic
part f_quad = (ig/2)[V_+1, V_+2] of fhat, on Y (V right, as in covd_pairs) AND on X (V left; missing in covd_pairs,
added here).  Every graph: one cut line, propagators on the others, all orders in eps (allorders.cut_parts: finite part
with log(3/2) (triangles) or log(4/3) (boxes), 1/eps, 1/eps^2; log(eps) asserted absent).

Exact primitive.  Let R^(2)_G (G = G0, GS) be the RAW order-g^2 planar density (all fields on both legs) and
U^(2) := K(R^(2)_G0 - R^(2)_GS) its tensor-homotopy primitive (M U^(2) = R^(2)_G0 - R^(2)_GS, checked).  The order-g^3
part of s_0 U^(2) with outputs (E, E', V) is delta_1 U^(2) := {S_3, U^(2)}: one leg of U^(2) (momentum p_i + p3) split
by a cubic vertex into (V(p3), E(p_i)) in the planar order of the position.  We test, per position and output pair,
    pi pi [ S^(3)_G0 - S^(3)_GS ] = pi pi delta_1 U^(2)        (V raw at p3, both components V_+ and V_-)   (*)
and report the naive d -> nabla completion of the order-g^2 class for comparison.
Usage: python3 ch64_gauge3.py LX LY [config A|B] [--gauges G0,GS]   (LX, LY in c, b (= fhat), g, be)
Writes out/ch64_<LX>_<LY>_<config>.json
"""
from pathlib import Path
import argparse, json, os, sys, time
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("LX"); ap.add_argument("LY")
ap.add_argument("config", nargs="?", default="A")
ap.add_argument("--gauges", default="G0,GS")
ap.add_argument("--skip-g3", action="store_true")
ap.add_argument("--positions", default="left,middle,right")
ap.add_argument("--pure", action="store_true", help="pure SYM vertices (no matter multiplet)")
ap.add_argument("--insertions", default=None, help="restrict delta_1 U to these insertions (left,midL,midR,right); 'none' skips")
ap.add_argument("--tag", default="", help="extra suffix of the output file")
ARGS = ap.parse_args() if __name__ == "__main__" else None
if ARGS is not None:
    os.environ["LX"], os.environ["LY"] = ARGS.LX, ARGS.LY
sys.path.insert(0, str(ROOT / "stage35" / "ch06_explicit"))
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import covd_pairs as CP  # noqa: E402  (stage24 planar machinery, letters LX, LY)
import ol_engine as E  # noqa: E402
from allorders import cut_parts, LOG  # noqa: E402

QP, MC, Exact, NP = CP.QP, CP.MC, CP.Exact, CP.NP
SPLUS, SMINUS = CP.SPLUS, CP.SMINUS
B, I1, I2 = CP.B, CP.I1, CP.I2
g_, y_, yb_ = CP.g_, CP.y_, CP.yb_
L32, L43 = LOG[2], LOG[3]
SECTORS = ("pure_gauge",) if ARGS and ARGS.pure else ("pure_gauge", "gauge_matter", "W", "Wbar")


def vertex_of(md, triple):
    md.active = list(triple) + [md.negof[m] for m in triple]
    V = MC.vertices(md, triple)
    md.active = list(md.modes)
    out = {}
    for key in SECTORS:
        out = md.S.add(out, V[key])
    return out


def quartic_of(md, modes):
    if not (ARGS and ARGS.pure):
        return md.quartic(modes)
    md.active = list(modes) + [md.negof[m] for m in modes]
    S, f = md.S, md.field
    V = [f(mu) for mu in range(4)]
    g2 = MC.GAUGE * MC.GAUGE
    out = {}
    for mu in range(4):
        for nu in range(4):
            out = S.add(out, MC.trace(S, (Exact.const(sp.Rational(-1, 4)) * g2) * (MC.comm(V[mu], V[nu]) * MC.comm(V[mu], V[nu]))))
    md.active = list(md.modes)
    want = sorted(md.idx[m] for m in modes)
    return {mono: cf for mono, cf in out.items() if sorted(gg // NP for gg in mono) == want}


class PGraph:
    """planar polygon: X(k1) - v1 - ... - vn - Y(-k_{n+1}); groups = externals per vertex (boundary order);
    xextra / yextra: the external V of f_quad on X (left of everything) / on Y (right of everything);
    project: pi on the letter legs (p1, p2) and V_mu only on p3 (False: every field on every leg, for R^(2))"""

    def __init__(self, groups, mom, kinds, key, xextra=None, yextra=None, project=True, colours=None, letters=None, source_boundary=None):
        n = len(groups)
        self.n, self.key = n, key
        lx, ly = letters or (CP.LX, CP.LY)
        left, right = source_boundary if source_boundary is not None else (([xextra] if xextra else []), ([yextra] if yextra else []))
        bnd = list(left) + [e for grp in groups for e in grp] + list(right)
        idxs = colours or ([0, I1, I2, 2] if len(bnd) == 3 else [0, I1, 2])
        assert len(idxs) == len(bnd) + 1
        colour = {e: (idxs[t], idxs[t + 1]) for t, e in enumerate(bnd)}
        pos = len(left)
        colour["k1"] = (idxs[pos], B)
        loop, shift = {"k1": [0, 0, 0, 0]}, [0, 0, 0, 0]
        for j, grp in enumerate(groups):
            for e in grp:
                shift = [sp.expand(a + b) for a, b in zip(shift, mom[e])]
            loop[f"k{j + 2}"] = list(shift)
            pos += len(grp)
            colour[f"k{j + 2}"] = (idxs[pos], B)
        self.shifts = [loop[f"k{j + 1}"] for j in range(n + 1)]
        self.md = md = CP.LoopModes(loop, {e: mom[e] for e in bnd}, colour)
        S = md.S
        self.edges = [f"k{j + 1}" for j in range(n + 1)]
        self.E = {e: md.edge(e) for e in self.edges}
        self.DG = {e: S.derivation(md.lifted(QP.DATA, key, [e, "-" + e])[0], 1) for e in self.edges}
        keep_letters = set(QP.LETTER_REP.values())
        ext_idx = {md.idx[e]: e for e in bnd}
        proj = QP.projector(md) if project else None
        self.V = []
        for j, grp in enumerate(groups):
            triple = [f"-k{j + 1}", f"k{j + 2}"] + list(grp)
            Vt = vertex_of(md, triple) if kinds[j] == "c" else quartic_of(md, triple)
            if project:
                if any(e in ("p1", "p2") for e in grp):
                    Vt = S.clean(proj(Vt))
                Vt = {mono: cf for mono, cf in Vt.items()
                      if all((ext_idx[gg // NP] not in ("p1", "p2") and gg % NP < 4) or
                             (ext_idx[gg // NP] in ("p1", "p2") and gg % NP in keep_letters)
                             for gg in mono if gg // NP in ext_idx)}
            self.V.append(Vt)
        sV = lambda a, mode: {(md.idx[mode] * NP + mu,): Exact.const(SPLUS[a][mu]) for mu in range(4) if SPLUS[a][mu] != 0}
        half = Exact.const(sp.I / 2) * MC.GAUGE
        last = f"-k{n + 1}"
        if xextra:     # X = (ig/2)[V_+1, V_+2] with the external V on the left: V(ext) V(k1)
            X = S.scale(half, S.add(S.mul(sV(0, xextra), sV(1, "k1")), S.scale(-1, S.mul(sV(1, xextra), sV(0, "k1")))))
        else:
            X = md.letter(lx, "k1", "")
        if yextra:     # Y = (ig/2)[V_+1, V_+2] with the external V on the right: V(loop) V(ext)
            Y = S.scale(half, S.add(S.mul(sV(0, last), sV(1, yextra)), S.scale(-1, S.mul(sV(1, last), sV(0, yextra)))))
        else:
            Y = md.letter(ly, last, "")
        self.O = S.mul(X, Y)
        if S.parity(self.O) == 1:
            self.O = S.mul({(md.eta,): Exact.const(1)}, self.O)
        if project and (xextra or yextra):     # pi on the letter part of the operator legs is not needed (loop)
            pass

    def numerator(self, marked):
        md, S = self.md, self.md.S
        F = self.O
        for j in range(self.n):
            F = S.mul(F, self.V[j])
            labs = [f"k{j + 1}"] + ([f"k{self.n + 1}"] if j == self.n - 1 else [])
            for lab in labs:
                if lab == marked:
                    F = S.scale(-1, self.E[lab].laplacian(1)(F))
                else:
                    F = MC.physical_propagator(md, self.E[lab], self.DG[lab], F)
            if not F:
                return {}
        return S.clean(F)

    def integrate(self, cache):
        """{k: {mono: sympy}} summed over the marked line; k = 0 finite (log symbols), k >= 1 coefficient of eps^-k"""
        out = {}
        key = tuple(tuple(s) for s in self.shifts)
        for c, marked in enumerate(self.edges, start=1):
            F = self.numerator(marked)
            for mono, cf in F.items():
                for alpha, val in CP.exact_terms(cf).items():
                    ck = (key, alpha)
                    if ck not in cache:
                        kmax = sum(alpha) // 2 + max(0, 3 - len(self.shifts))
                        cache[ck] = cut_parts(alpha, self.shifts, kmax)
                    for k, d in cache[ck].items():
                        if d[c] != 0:
                            out.setdefault(k, {})
                            out[k][mono] = sp.expand(out[k].get(mono, 0) + val * d[c])
        return {k: {m: v for m, v in d.items() if sp.expand(v) != 0} for k, d in out.items()}


def read(md, values):
    """{(E, E', mu): value} with the output normalization of stage24 (letters at p1, p2; V_mu at p3)"""
    out = {}
    for mono, v in values.items():
        v = sp.expand(v)
        if v == 0:
            continue
        k = {md.modes[gg // NP]: gg % NP for gg in mono if gg != md.eta}
        Ev, Ep = CP.QA.FIELD_LETTER[MC.NAMES[k["p1"]]], CP.QA.FIELD_LETTER[MC.NAMES[k["p2"]]]
        val = v * CP.QA.OUT_NORM[Ev] * CP.QA.OUT_NORM[Ep]
        out[(Ev, Ep, k.get("p3"))] = sp.expand(out.get((Ev, Ep, k.get("p3")), 0) + val)
    return out


def to_exact(md, d, part):
    """{mono: sympy with log symbols} -> engine polynomial of one part ('rat', 'L32', 'L43')"""
    out = {}
    for m, v in d.items():
        v = sp.expand(v)
        if part == "rat":
            c = sp.expand(v.subs({L32: 0, L43: 0}))
        else:
            c = sp.expand(v.coeff({"L32": L32, "L43": L43}[part]))
        if c != 0:
            out[m] = Exact.const(c)
    return out


def relabel(md_from, md_to, poly, mapping):
    S = md_to.S
    out = {}
    for mono, c in poly.items():
        acc = {(): Exact.const(1)}
        for gg in mono:
            if gg == md_from.eta:
                ng = md_to.eta
            else:
                ng = md_to.idx[mapping.get(md_from.modes[gg // NP], md_from.modes[gg // NP])] * NP + gg % NP
            acc = S.mul(acc, {(ng,): Exact.const(1)})
        out = S.add(out, S.scale(c, acc))
    return out


def raw_order2(mom, legs, colours, key, cache):
    """raw order-g^2 planar density with outputs at the modes legs = (m1, m2) (all fields), gauge key"""
    G = PGraph([(legs[0],), (legs[1],)], mom, "cc", key, project=False, colours=colours)
    vals = G.integrate(cache)
    return G, vals


def delta1_U(mom, posn, cache, log):
    """pi pi delta_1 U^(2) for one insertion: posn in left, midL (E V | E'), midR (E | V E'), right"""
    # U legs: u (split leg) and the spectator; colours of the planar order (0, I1, I2, 2)
    p1, p2, p3 = mom["p1"], mom["p2"], mom["p3"]
    add = lambda a, b: [sp.expand(x + y) for x, y in zip(a, b)]
    if posn in ("left", "midL"):
        m2 = dict(mom, u=add(p1, p3))
        legs, ucol, scol, spec = ("u", "p2"), (0, I2), (I2, 2), "p2"
        vmodes = ["p3", "p1", "-u"] if posn == "left" else ["p1", "p3", "-u"]
        vcols = {"p3": (0, I1), "p1": (I1, I2)} if posn == "left" else {"p1": (0, I1), "p3": (I1, I2)}
        Ucolours = [0, I2, 2]
    else:
        m2 = dict(mom, u=add(p2, p3))
        legs, ucol, scol, spec = ("p1", "u"), (I1, 2), (0, I1), "p1"
        vmodes = ["p3", "p2", "-u"] if posn == "midR" else ["p2", "p3", "-u"]
        vcols = {"p3": (I1, I2), "p2": (I2, 2)} if posn == "midR" else {"p2": (I1, I2), "p3": (I2, 2)}
        Ucolours = [0, I1, 2]
    R, U = {}, {}
    for key in ("G0", "GS"):
        G, vals = raw_order2(m2, legs, Ucolours, key, cache)
        R[key] = (G, vals)
        log[f"{posn} R2 {key}: 1/eps^k terms"] = {k: len(v) for k, v in vals.items() if k >= 1}
    G0, vals0 = R["G0"]
    GS, valsS = R["GS"]
    md2 = G0.md
    S2 = md2.S
    M2 = E.free_derivation(md2, list(legs))
    K2 = E.homotopy_K(md2, list(legs))
    pi2 = E.pi_automorphism(md2, list(legs))
    mapS = {m: m for m in GS.md.modes}
    Ufull = {}
    for part in ("rat", "L32"):
        D0 = to_exact(md2, vals0.get(0, {}), part)
        DS = relabel(GS.md, md2, to_exact(GS.md, valsS.get(0, {}), part), mapS)
        D = S2.clean(S2.sub(D0, DS))
        log[f"{posn} M D = 0 ({part})"] = not S2.clean(M2(D))
        log[f"{posn} pi pi D = 0 ({part})"] = not S2.clean(pi2(D))
        Up = S2.clean(K2(D))
        log[f"{posn} D = M K D ({part})"] = not S2.clean(S2.sub(M2(Up), D))
        Ufull[part] = Up
    # delta_1 on the split leg u, in a mode set containing p1, p2, p3, u
    ext = {"p1": p1, "p2": p2, "p3": p3, "u": m2["u"]}
    col = {"u": ucol, spec: scol}
    col.update(vcols)
    md3 = CP.LoopModes({}, ext, col)
    S3 = md3.S
    V3 = vertex_of(md3, vmodes)
    proj = QP.projector(md3)
    out = {}
    for part, Up in Ufull.items():
        U3 = relabel(md2, md3, Up, {})
        T = S3.clean(E.cut(md3, "u", V3, U3))
        T = S3.clean(proj(T))
        keep = set(QP.LETTER_REP.values())
        T = {mono: c for mono, c in T.items()
             if all((md3.modes[gg // NP] == "p3" and gg % NP < 4) or (md3.modes[gg // NP] in ("p1", "p2") and gg % NP in keep)
                    for gg in mono if gg != md3.eta)}
        sym = {"rat": 1, "L32": L32}[part]
        for k, v in read(md3, {m: c.sym() for m, c in T.items()}).items():
            out[k] = sp.expand(out.get(k, 0) + v * sym)
    return out


def main():
    cfg, gauges = ARGS.config, ARGS.gauges.split(",")
    p1, p2, p3 = CP.CONFIGS[cfg]
    mom = {"p1": p1, "p2": p2, "p3": p3}
    b, c = CP.plus(p1), CP.plus(p2)
    res = {"pair": [CP.LX, CP.LY], "config": cfg, "p1": [str(x) for x in p1], "p2": [str(x) for x in p2],
           "p3": [str(x) for x in p3], "gauges": gauges}
    cache, t0 = {}, time.time()
    yq = ([("f_quad triangle (Y)", [("p1",), ("p2",)], "cc", None, "p3")] if CP.LY == "b" else [])
    xq = ([("f_quad triangle (X)", [("p1",), ("p2",)], "cc", "p3", None)] if CP.LX == "b" else [])
    graphs = {
        "left": [("box", [("p3",), ("p1",), ("p2",)], "ccc", None, None),
                 ("quartic at v1", [("p3", "p1"), ("p2",)], "qc", None, None),
                 ("quartic at v2", [("p3",), ("p1", "p2")], "cq", None, None)] + xq,
        "middle": [("box", [("p1",), ("p3",), ("p2",)], "ccc", None, None),
                   ("quartic at v1", [("p1", "p3"), ("p2",)], "qc", None, None),
                   ("quartic at v2", [("p1",), ("p3", "p2")], "cq", None, None)],
        "right": [("box", [("p1",), ("p2",), ("p3",)], "ccc", None, None),
                  ("quartic at v1", [("p1", "p2"), ("p3",)], "qc", None, None),
                  ("quartic at v2", [("p1",), ("p2", "p3")], "cq", None, None)] + yq,
    }
    # order-g^2 class (projected) for the naive completion
    G = PGraph([("p1",), ("p2",)], mom, "cc", "G0")
    cal = read(G.md, G.integrate(cache).get(0, {}))
    eps_bc = sp.expand(b[0] * c[1] - b[1] * c[0])
    D = {(k[0], k[1]): sp.expand(v / eps_bc) for k, v in cal.items()}
    res["order-g^2 class / eps(b,c) (G0)"] = {" ".join(k): str(v) for k, v in D.items()}
    print("order-2 class", D, f"[{time.time() - t0:.0f}s]", flush=True)
    pred_lin = {"left": lambda V: c[1] * V[0] - c[0] * V[1],
                "middle": lambda V: -(c[1] * V[0] - c[0] * V[1]) + (b[0] * V[1] - b[1] * V[0]),
                "right": lambda V: -(b[0] * V[1] - b[1] * V[0])}
    S3 = {}
    positions = ARGS.positions.split(",")
    graphs = {k: v for k, v in graphs.items() if k in positions}
    if not ARGS.skip_g3:
        for key in gauges:
            for posn, glist in graphs.items():
                tot = {}
                for name, groups, kinds, xe, ye in glist:
                    Gr = PGraph(groups, mom, kinds, key, xextra=xe, yextra=ye)
                    vals = Gr.integrate(cache)
                    r = read(Gr.md, vals.get(0, {}))
                    divs = {k: read(Gr.md, v) for k, v in vals.items() if k >= 1}
                    res.setdefault("graphs", {}).setdefault(key, {}).setdefault(posn, {})[name] = {
                        "finite": {" ".join(map(str, kk)): str(v) for kk, v in r.items()},
                        "divergent": {f"eps^-{k}": {" ".join(map(str, kk)): str(v) for kk, v in d.items() if v != 0}
                                      for k, d in divs.items()}}
                    for kk, v in r.items():
                        tot[kk] = sp.expand(tot.get(kk, 0) + v)
                    print(key, posn, name, len(r), "terms", {k: len(d) for k, d in divs.items()},
                          f"[{time.time() - t0:.0f}s]", flush=True)
                S3[(key, posn)] = tot
    # exact primitive: delta_1 U^(2)
    log = {}
    T = {}
    need = {"left": ["left"], "middle": ["midL", "midR"], "right": ["right"]}
    ins = [q for p in positions for q in need[p]]
    if ARGS.insertions:
        ins = [] if ARGS.insertions == "none" else ARGS.insertions.split(",")
    cache.clear()
    for posn in ins:
        T[posn] = delta1_U(mom, posn, cache, log)
        print("delta_1 U", posn, len(T[posn]), f"[{time.time() - t0:.0f}s]", flush=True)
    res["transport checks (order g^2, raw planar density)"] = log
    Tpos = {"left": T.get("left", {}), "right": T.get("right", {}), "middle": {}}
    for k in set(T.get("midL", {})) | set(T.get("midR", {})):
        Tpos["middle"][k] = sp.expand(T.get("midL", {}).get(k, 0) + T.get("midR", {}).get(k, 0))
    res["delta_1 U^(2) per insertion (E, E', mu): value"] = {p: {" ".join(map(str, k)): str(v) for k, v in d.items()}
                                                            for p, d in T.items()}
    Vsym = sp.symbols("Vp1 Vp2")
    cmp, allok = {}, True
    for posn in positions:
        if ("G0", posn) not in S3:
            continue
        diff = {}
        for kk, v in S3[("G0", posn)].items():
            diff[kk] = sp.expand(diff.get(kk, 0) + v)
        for kk, v in S3.get(("GS", posn), {}).items():
            diff[kk] = sp.expand(diff.get(kk, 0) - v)
        pairs = {(e1, e2) for (e1, e2, mu) in list(diff) + list(Tpos[posn])} | set(D)
        for EE in sorted(pairs):
            w = {mu: diff.get((EE[0], EE[1], mu), 0) for mu in range(4)}
            t = {mu: Tpos[posn].get((EE[0], EE[1], mu), 0) for mu in range(4)}
            gp, tp = CP.vplus_parts(w), CP.vplus_parts(t)
            pr = sp.expand(-sp.I * g_ * D.get(EE, 0) * pred_lin[posn](Vsym))
            naive = [sp.expand(pr.coeff(Vsym[0])), sp.expand(pr.coeff(Vsym[1]))]
            ok = all(sp.expand(x - y) == 0 for x, y in zip(gp, tp))
            allok &= ok
            cmp[f"{posn} {EE[0]} {EE[1]}"] = {
                "G0 - GS graphs: V+1, V+2, V-1, V-2": [str(x) for x in gp],
                "delta_1 U^(2): V+1, V+2, V-1, V-2": [str(x) for x in tp],
                "(*) equal": ok,
                "naive d->nabla completion of the order-g^2 class: V+1, V+2": [str(x) for x in naive]}
            print(" ", posn, EE, "graphs", gp, "delta1U", tp, ok, flush=True)
    res["comparison (*)"] = cmp
    res["(*) holds on every position and output pair"] = allok
    res["seconds"] = round(time.time() - t0)
    suffix = ("" if ARGS.positions == "left,middle,right" else "_" + ARGS.positions.replace(",", "-")) + ARGS.tag + ("_pure" if ARGS.pure else "")
    (HERE / "out" / f"ch64_{CP.LX}_{CP.LY}_{cfg}{suffix}.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    print("ALL (*):", allok, res["seconds"], "s")


if __name__ == "__main__":
    main()
