#!/usr/bin/env python3
"""Stage 31, two loops: non-planar colour flows of the fan in G0, computed directly with the engine.

For every fan graph (the 6 orders of the letters X0 X1 X2 along the chain; O keeps the order tr(X0 X1 X2 Z)) and
every choice of cyclic orders at its three cubic vertices (8 ribbon embeddings, genus 0 or 1), the double-line
colours are read off the faces (every face a distinct index, external legs as univalent vertices), and the projected
G0 numerator is computed at the generic holomorphic point (scan.py) for one or two cut lines.

Prediction from colour factorization (every cubic vertex of the manuscript action is f-, t- or W-bar-type; the fields
at a vertex do not change its colour tensor):  W = s * C(word_sigma; E, E') * N_c^sigma,  where
  word_sigma = the letters in chain order (X at v0, v1, v2), C its planar constant (stage24/q2_fan.json, raw),
  N_c^sigma  = the fan numerator of the graph in its own labels at the point,
  s = prod over vertices of (+1 for the reference cyclic order (spoke, E|chain_in, chain_out), -1 for the reversed one)
      for f/t-type vertices (vector-vector-vector or vector-chiral-chiral), +1 for W-bar-type (chiral^3).
Writes out/np_check.json.   Usage: python3 np_check.py [word;word] [cuts]
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp
import graphs as GR
import topologies as TP
import scan as SC

OUT = Path(__file__).resolve().parent / "out"
LOC = {"I": sp.I, "g": sp.Symbol("g"), "ybar": sp.Symbol("ybar")}
VEC = {"c", "b"}


def fan_graphs():
    out = []
    for G in TP.abstract_graphs():
        if G["n4"] or len({b[0] for a, b in G["matching"] if a[0] == "O"} | {a[0] for a, b in G["matching"] if b[0] == "O"}) != 3:
            continue
        out.append(G)
    return out


def roles(G):
    """v0 (E vertex), v1 (middle), v2 (E' vertex); spoke dart, chain darts, letter index at each"""
    vE, vE2 = G["ext"]["E"], G["ext"]["E'"]
    vm = [v for v in G["inter"] if v not in (vE, vE2)][0]
    spoke, letter, chain = {}, {}, {}
    for a, b in G["matching"]:
        for x, y in ((a, b), (b, a)):
            if y[0] == "O":
                spoke[x[0]] = x
                letter[x[0]] = int(y[1][1])
            elif x[0] != "O" and y[0] != "O":
                chain[(x[0], y[0])] = x
    return (vE, vm, vE2), spoke, letter, chain


def colours(G, orders):
    """faces with distinct labels; the external legs end on one extra vertex oo, whose cyclic order is chosen so that
    no external leg has the same face on both sides (if both orders allow it, the one with more faces).
    orders: {vertex: [darts]} incl. O.  Returns (colours, genus, number of faces) or (None, None, None)."""
    best = None
    ext = [(G["ext"]["E"], "E"), (G["ext"]["E'"], "E'"), ("O", "Z")]
    for oo_order in ([0, 1, 2], [0, 2, 1]):
        sigma, alpha = {}, {}
        for v, ordv in orders.items():
            for i, d in enumerate(ordv):
                sigma[d] = ordv[(i + 1) % len(ordv)]
        oo = [("oo",) + ext[k] for k in oo_order]
        for i, d in enumerate(oo):
            sigma[d] = oo[(i + 1) % 3]
        for a, b in G["matching"]:
            alpha[a], alpha[b] = b, a
        for d in ext:
            u = ("oo",) + d
            alpha[d], alpha[u] = u, d
        perm = {d: alpha[sigma[d]] for d in sigma}
        face, nF = {}, 0
        for d in perm:
            if d in face:
                continue
            x = d
            while x not in face:
                face[x] = nF
                x = perm[x]
            nF += 1
        sinv = {b: a for a, b in sigma.items()}
        col = {d: (face[sinv[d]], face[d]) for d in sigma if d[0] != "oo"}
        if any(col[d][0] == col[d][1] for d in ext):
            continue
        V, E = len(orders) + 1, len(alpha) // 2
        genus = (2 - (V - E + nF)) // 2
        if best is None or nF > best[2]:
            best = (col, genus, nF)
    return best if best else (None, None, None)


def Nc_point(G, gr, cut):
    """fan numerator (q2_fan formula) of the graph in its own labels at the numerical point, / eps(b,c)^2"""
    (v0, v1, v2), spoke, letter, chain = roles(G)
    md = gr.md
    def coords(mode):                     # momentum = x b + y c  ->  (x, y)
        m = md.momS[mode]
        bp, cp = SC.CV.plus(SC.B), SC.CV.plus(SC.C)
        mp = [sp.expand(sum(GR.MC.SIG[mu][0, a] * m[mu] for mu in range(4))) for a in range(2)]
        x, y = sp.symbols("x y")
        sol = sp.solve([sp.Eq(x * bp[0] + y * cp[0], mp[0]), sp.Eq(x * bp[1] + y * cp[1], mp[1])], [x, y])
        return (sol[x], sol[y])
    e = lambda u, v: sp.expand(u[0] * v[1] - u[1] * v[0])
    # momenta flowing in the q2_fan orientation: spokes O -> v_r, chain v0 -> v1 -> v2
    def mom_from(dart):
        return md.dart_mode[dart]
    k = {r: coords(mom_from(spoke[v])) for r, v in enumerate((v0, v1, v2))}
    k = {r: (-k[r][0], -k[r][1]) for r in k}          # mode at the vertex end is -k (incoming to v from O)
    # chain r1: v0 -> v1, r2: v1 -> v2 (mode at the v0 end of the v0-v1 line, etc.)
    r1 = coords(md.dart_mode[chain[(v0, v1)]])
    r2 = coords(md.dart_mode[chain[(v1, v2)]])
    rr = {0: (-1, 0), 1: r1, 2: r2}
    lab = {}
    for name, d in (("k0", spoke[v0]), ("k1", spoke[v1]), ("k2", spoke[v2]), ("r1", chain[(v0, v1)]), ("r2", chain[(v1, v2)])):
        m = md.dart_mode[d]
        lab[m.lstrip("-")] = name
    c = lab[cut]
    kind, m_ = c[0], int(c[1])
    skip = {m_} if kind == "k" else {m_ - 1, m_}
    val = sp.Integer(1)
    for j in range(3):
        if j not in skip:
            val *= e(k[j], rr[j])
    if kind == "r":
        val *= e(k[m_ - 1], k[m_])
    return sp.nsimplify(val) if False else val, c, {0: letter[v0], 1: letter[v1], 2: letter[v2]}


def vertex_sign(types):
    """types of the three legs: 'v' or 'c'; f/t-type -> -1 under reversal, W-bar (ccc) -> +1"""
    return 1 if types.count("c") == 3 else -1


def main():
    words = [tuple(w.split(",")) for w in (sys.argv[1].split(";") if len(sys.argv) > 1 else ["b,b,b", "g,b,be", "b,b,be"])]
    cuts_wanted = sys.argv[2].split(",") if len(sys.argv) > 2 else None
    q2 = json.load(open(Path(__file__).resolve().parents[2] / "stage24" / "q2_fan.json"))["rows"]
    res, ok_all, n = {}, True, 0
    for G in fan_graphs():
        (v0, v1, v2), spoke, letter, chain = roles(G)
        # reference orders: v0 (spoke, E, chain), v1 (spoke, chain to v0, chain to v2), v2 (spoke, chain, E')
        ref = {v0: [spoke[v0], (v0, "E"), chain[(v0, v1)]],
               v1: [spoke[v1], chain[(v1, v0)], chain[(v1, v2)]],
               v2: [spoke[v2], chain[(v2, v1)], (v2, "E'")]}
        for flips in itertools.product((0, 1), repeat=3):
            orders = {"O": [("O", "X0"), ("O", "X1"), ("O", "X2"), ("O", "Z")]}
            for f, v in zip(flips, (v0, v1, v2)):
                o = ref[v]
                orders[v] = [o[0], o[2], o[1]] if f else list(o)
            col, genus, nF = colours(G, orders)
            if col is None:
                res[f"{TP.describe(G)} | flips {flips}"] = "skipped: an external leg has one face on both sides"
                continue
            emb = {"colour": col}
            gr = GR.Graph(G, emb, {"X0": SC.vec(*SC.KAP[0]), "X1": SC.vec(*SC.KAP[1])}, SC.vec(1, 0), SC.vec(0, 1), keys=("G0",))
            for word in words:
                O, odd = gr.operator(word)
                for cut in (cuts_wanted or gr.labels[:1]):
                    t0 = time.time()
                    W = gr.cls(gr.amplitude(O, cut, "G0"))
                    Nc, cname, let = Nc_point(G, gr, cut)
                    wsig = tuple(word[let[r]] for r in range(3))
                    C = {k: sp.sympify(v, locals=LOC) * (-1 if odd else 1) for k, v in q2[" ".join(wsig)]["C_s (graph)"].items()}
                    rows = {}
                    for pair in set(C) | {f"{a} {b}" for a, b in W}:
                        E, Ep = pair.split()
                        types = [["v" if wsig[0] in VEC else "c", "v" if E in VEC else "c"],
                                 ["v" if wsig[1] in VEC else "c"], ["v" if wsig[2] in VEC else "c", "v" if Ep in VEC else "c"]]
                        # chain line types: forced by the vertex rules (vvv, vcc, ccc)
                        t01 = "v" if types[0].count("c") % 2 == 0 else "c"
                        t12 = "v" if types[2].count("c") % 2 == 0 else "c"
                        vt = [types[0] + [t01], types[1] + [t01, t12], types[2] + [t12]]
                        s = 1
                        for f, ty in zip(flips, vt):
                            if f:
                                s *= vertex_sign(ty)
                        pred = sp.expand(s * C.get(pair, 0) * Nc)
                        got = sp.expand(W.get((E, Ep), 0) / SC.EPS_BC ** 2)
                        ok = sp.expand(pred - got) == 0
                        ok_all &= ok
                        rows[pair] = {"engine": str(got), "predicted": str(pred), "ok": ok}
                    key = f"{TP.describe(G)} | flips {flips} | genus {genus} | {' '.join(word)} | cut {cut} ({cname}) | chain order {' '.join(wsig)}"
                    extc = {"E": col[(G["ext"]["E"], "E")], "E'": col[(G["ext"]["E'"], "E'")], "Z": col[("O", "Z")]}
                    ext_faces = {x for c_ in extc.values() for x in c_}
                    inner = nF - len(ext_faces)
                    rows["_colour"] = {"external colours": {k: list(v) for k, v in extc.items()}, "faces": nF, "inner faces (powers of N)": inner}
                    res[key] = rows
                    n += 1
                    print(key, {p: r["ok"] for p, r in rows.items() if p != "_colour"}, "inner faces", inner, round(time.time() - t0, 1), "s", flush=True)
                    json.dump({"rows": res, "all ok": ok_all, "configurations": n}, open(OUT / "np_check.json", "w"), indent=1)
    print("ALL OK", ok_all, n)


if __name__ == "__main__":
    main()
