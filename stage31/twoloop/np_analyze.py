#!/usr/bin/env python3
"""Stage 31, two loops: re-evaluate the colour-factorization prediction of np_check.py with the complete rule.

np_check.py stored, for every fan graph (letter order sigma), ribbon embedding (flips at v0, v1, v2) and output pair,
the engine value W and a first prediction s_old C N_c.  Two corrections to that first rule:
  (1) chain-line types: enumerate (t01, t12) in {v, c}^2 and keep the assignments for which every cubic vertex is
      vvv, vcc or ccc (the first rule used a parity shortcut that mislabels a W-bar vertex as vcc);
  (2) degenerate vertices: with a distinct index per face, a vertex whose three corners lie on ONE face admits both
      cyclic orientations, so its colour weight is the sum (+1) + sigma_v:  0 for f/t-type, 2 for W-bar-type;
      otherwise the weight is +1 (reference orientation) or sigma_v (reversed), sigma = -1 (f/t), +1 (W-bar).
Prediction: W = (prod_v weight_v) C(word_sigma; E, E') N_c^sigma;  C N_c = predicted_old / s_old.
Writes out/np_analyze.json.
"""
from pathlib import Path
import itertools, json, re
import sympy as sp
import np_check as NP
import topologies as TP

OUT = Path(__file__).resolve().parent / "out"
LOC = {"I": sp.I, "g": sp.Symbol("g"), "ybar": sp.Symbol("ybar")}
VEC = {"c", "b"}


def types_valid(wsig, E, Ep):
    ty = lambda x: "v" if x in VEC else "c"
    ok = lambda legs: sorted(legs) in (["v", "v", "v"], ["c", "c", "v"], ["c", "c", "c"])
    out = []
    for t01, t12 in itertools.product("vc", repeat=2):
        vt = [[ty(wsig[0]), ty(E), t01], [ty(wsig[1]), t01, t12], [ty(wsig[2]), t12, ty(Ep)]]
        if all(ok(v) for v in vt):
            out.append(vt)
    return out


def old_types(wsig, E, Ep):
    ty = lambda x: "v" if x in VEC else "c"
    types = [[ty(wsig[0]), ty(E)], [ty(wsig[1])], [ty(wsig[2]), ty(Ep)]]
    t01 = "v" if types[0].count("c") % 2 == 0 else "c"
    t12 = "v" if types[2].count("c") % 2 == 0 else "c"
    return [types[0] + [t01], types[1] + [t01, t12], types[2] + [t12]]


def main():
    data = json.load(open(OUT / "np_check.json"))["rows"]
    graphs = {TP.describe(G): G for G in NP.fan_graphs()}
    res, ok_all, n, n_degenerate, ambiguous = {}, True, 0, 0, 0
    for key, rows in data.items():
        if isinstance(rows, str):
            continue
        parts = [s.strip() for s in key.split("|")]
        G = graphs[parts[0]]
        flips = tuple(int(x) for x in re.findall(r"\d", parts[1]))
        wsig = tuple(parts[5].replace("chain order ", "").split())
        (v0, v1, v2), spoke, letter, chain = NP.roles(G)
        ref = {v0: [spoke[v0], (v0, "E"), chain[(v0, v1)]], v1: [spoke[v1], chain[(v1, v0)], chain[(v1, v2)]],
               v2: [spoke[v2], chain[(v2, v1)], (v2, "E'")]}
        orders = {"O": [("O", "X0"), ("O", "X1"), ("O", "X2"), ("O", "Z")]}
        for f, v in zip(flips, (v0, v1, v2)):
            o = ref[v]
            orders[v] = [o[0], o[2], o[1]] if f else list(o)
        col, genus, nF = NP.colours(G, orders)
        degenerate = [len({col[d][1] for d in orders[v]}) == 1 for v in (v0, v1, v2)]
        n_degenerate += any(degenerate)
        out = {}
        for pair, r in rows.items():
            if pair == "_colour":
                continue
            E, Ep = pair.split()
            s_old = 1
            for f, ty in zip(flips, old_types(wsig, E, Ep)):
                if f:
                    s_old *= NP.vertex_sign(ty)
            CN = sp.expand(sp.sympify(r["predicted"], locals=LOC) / s_old)
            vts = types_valid(wsig, E, Ep)
            if len(vts) != 1:
                ambiguous += 1
                out[pair] = {"ambiguous chain types": len(vts)}
                continue
            w = 1
            for f, ty, dg in zip(flips, vts[0], degenerate):
                sig = NP.vertex_sign(ty)
                w *= (1 + sig) if dg else (sig if f else 1)
            pred = sp.expand(w * CN)
            got = sp.sympify(r["engine"], locals=LOC)
            ok = sp.expand(pred - got) == 0
            ok_all &= ok
            n += 1
            out[pair] = {"engine": str(got), "prediction": str(pred), "ok": ok, "vertex types": vts[0],
                         "degenerate vertices": degenerate}
        res[key] = {"genus": genus, "faces": nF, "rows": out}
    summary = {"rows compared": n, "all ok": ok_all, "embeddings with a degenerate vertex": n_degenerate,
               "ambiguous rows": ambiguous,
               "genus-1 rows ok": all(v["ok"] for k, e in res.items() if e["genus"] == 1 for v in e["rows"].values() if "ok" in v)}
    json.dump({"summary": summary, "rows": res}, open(OUT / "np_analyze.json", "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
