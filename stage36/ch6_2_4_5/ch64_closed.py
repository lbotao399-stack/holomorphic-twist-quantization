#!/usr/bin/env python3
"""Stage 36 / Ch6-4: the order-g^3 external-V outputs of a CLOSED single-trace word tr(X Y) from its two gap densities.

For tr(X Y) the one-loop outputs with letters E (p1), E' (p2) and V_mu (p3) are cyclic words: class A = tr(E E' V)
(= positions left and right of a gap density) and class B = tr(E V E') (= position middle), summed over the two gaps
(the densities of the pairs (X, Y) and (Y, X); for X = Y the two gaps coincide).  For an s_0-closed word the gauge
homotopy gives  R_G0 - R_GS = s_0 U  exactly, whose order-g^3 part on these outputs is  delta_1 U^(2) + M U^(3);
M U^(3) cannot reach V_mu(p3) with two letters at this momentum degree (it would be the transverse V equation of
motion, of degree >= 2), so the test is
    sum over gaps and positions of a class [ (G0 graphs - GS graphs) - delta_1 U^(2) ] = 0        (closed)
together with the per-position values (open densities), which differ by the telescoping terms U(s_0 O_gap).
Usage: python3 ch64_closed.py X Y [suffix]     -> out/ch64_closed_<X>_<Y><suffix>.json
"""
from pathlib import Path
import json, sys
import sympy as sp

SIG = None


def vplus_parts(w):
    """V_mu coefficients -> (V_+1, V_+2, V_-1, V_-2) coefficients (engine sigma matrices)"""
    global SIG
    if SIG is None:
        sys.path.insert(0, str(HERE.parents[1] / "stage31" / "oneloop"))
        import ol_engine as E
        SIG = E.MC.SIG
    A = sp.symbols("A1 A2 B1 B2")
    eqs = [sp.Eq(sum(A[a] * SIG[mu][0, a] + A[2 + a] * SIG[mu][1, a] for a in range(2)), w.get(mu, 0)) for mu in range(4)]
    sol = sp.solve(eqs, A, dict=True)[0]
    return [sol[x] for x in A]

HERE = Path(__file__).resolve().parent
LOC = {"I": sp.I, "g": sp.Symbol("g"), "log3_2": sp.Symbol("log3_2"), "log4_3": sp.Symbol("log4_3"),
       "sqrt": sp.sqrt, "y": sp.Symbol("y"), "ybar": sp.Symbol("ybar")}


def load(X, Y, suffix):
    out = {"S": {}, "T": {}, "naive": {}}
    files = [HERE / "out" / f"ch64_{X}_{Y}_A{suffix}.json"]
    if not files[0].exists():
        import glob as _g
        files = sorted(Path(f) for f in _g.glob(str(HERE / "out" / f"ch64_{X}_{Y}_A_*{suffix}.json")))
    for f in files:
        r = json.load(open(f))
        for gauge, sign in (("G0", 1), ("GS", -1)):
            for pos, graphs in r.get("graphs", {}).get(gauge, {}).items():
                for name, d in graphs.items():
                    for k, v in d["finite"].items():
                        acc = out["S"].setdefault(pos, {})
                        acc[k] = sp.expand(acc.get(k, 0) + sign * sp.sympify(v, locals=LOC))
                    assert not any(d["divergent"].values()), (f, gauge, pos, name, "pole after the species sum")
        T = r["delta_1 U^(2) per insertion (E, E', mu): value"]
        for ins, d in T.items():
            pos = {"left": "left", "right": "right", "midL": "middle", "midR": "middle"}[ins]
            for k, v in d.items():
                acc = out["T"].setdefault(pos, {})
                acc[k] = sp.expand(acc.get(k, 0) + sp.sympify(v, locals=LOC))
        for k, v in r.get("comparison (*)", {}).items():
            out["naive"][k] = v
    return out


def main():
    X, Y = sys.argv[1], sys.argv[2]
    suffix = sys.argv[3] if len(sys.argv) > 3 else ""
    gaps = [load(X, Y, suffix)] + ([] if X == Y else [load(Y, X, suffix)])
    mult = 2 if X == Y else 1
    res = {"word": f"tr({X} {Y})", "gaps": len(gaps) * mult, "per position (open density, first gap)": {}, "closed": {}}
    g1 = gaps[0]
    for pos in ("left", "middle", "right"):
        keys = set(g1["S"].get(pos, {})) | set(g1["T"].get(pos, {}))
        res["per position (open density, first gap)"][pos] = {
            k: {"G0 - GS": str(g1["S"].get(pos, {}).get(k, 0)), "delta_1 U": str(g1["T"].get(pos, {}).get(k, 0)),
                "difference": str(sp.expand(g1["S"].get(pos, {}).get(k, 0) - g1["T"].get(pos, {}).get(k, 0)))}
            for k in sorted(keys)}
    ok = True
    for cls, poss in (("A = tr(E E' V): left + right", ("left", "right")), ("B = tr(E V E'): middle", ("middle",))):
        tot = {}
        for gp in gaps:
            for pos in poss:
                for part, sign in (("S", 1), ("T", -1)):
                    for k, v in gp[part].get(pos, {}).items():
                        tot[k] = sp.expand(tot.get(k, 0) + mult * sign * v)
        nz = {k: str(v) for k, v in tot.items() if v != 0}
        # compare the closed residual with the naive d -> nabla completion of the order-g^2 class (sum over gaps)
        cmpn, okn = {}, True
        kappas = res.setdefault("_kappas", [])
        pairs = {tuple(k.split()[:2]) for k in tot} | {tuple(k.split()[1:3]) for gp in gaps for k in gp["naive"]
                                                         if k.split()[0] in poss}
        for EE in sorted(pairs):
            w = {mu: tot.get(f"{EE[0]} {EE[1]} {mu}", 0) for mu in range(4)}
            vp = [sp.expand(x) for x in vplus_parts(w)]
            nv = [sp.Integer(0), sp.Integer(0)]
            for gp in gaps:
                for pos in poss:
                    e = gp["naive"].get(f"{pos} {EE[0]} {EE[1]}")
                    if e:
                        nv = [nv[i] + mult * sp.sympify(e["naive d->nabla completion of the order-g^2 class: V+1, V+2"][i],
                                                          locals=LOC) for i in range(2)]
            same = all(sp.expand(vp[i] - nv[i]) == 0 for i in range(2)) and vp[2] == 0 and vp[3] == 0
            okn &= same
            kap = None
            nz_n = [i for i in range(2) if sp.expand(nv[i]) != 0]
            if nz_n and vp[2] == 0 and vp[3] == 0:
                k0 = sp.nsimplify(sp.expand(vp[nz_n[0]] / nv[nz_n[0]]))
                if all(sp.expand(vp[i] - k0 * nv[i]) == 0 for i in range(2)):
                    kap = k0
            kappas.append(kap)
            cmpn[" ".join(EE)] = {"residual V+1, V+2, V-1, V-2": [str(x) for x in vp], "naive completion V+1, V+2":
                                  [str(sp.expand(x)) for x in nv], "equal": same,
                                  "residual = kappa x naive completion, kappa": str(kap)}
        res.setdefault("residual = naive d->nabla completion of the class", {})[cls] = {"equal": okn, "detail": cmpn}
        res["closed"][cls] = {"residual (should be 0)": nz, "zero": not nz,
                              "G0 - GS (sum)": {k: str(sp.expand(sum(mult * gp["S"].get(p, {}).get(k, 0) for gp in gaps for p in poss)))
                                                for k in sorted({k for gp in gaps for p in poss for k in gp["S"].get(p, {})})}}
        ok &= not nz
    res["closed word: G0 - GS = delta_1 U^(2) on every output"] = ok
    ks = res.pop("_kappas", [])
    res["kappa (residual / naive completion), common to all outputs"] = str(ks[0]) if ks and all(k is not None and k == ks[0] for k in ks) else str(ks)
    (HERE / "out" / f"ch64_closed_{X}_{Y}{suffix}.json").write_text(json.dumps(res, indent=1) + "\n")
    print(res["word"], "closed identity:", ok, "| residual = naive completion:",
          {c: d["equal"] for c, d in res.get("residual = naive d->nabla completion of the class", {}).items()},
          "| kappa:", res["kappa (residual / naive completion), common to all outputs"])
    for cls, d in res["closed"].items():
        print("  ", cls, "zero:", d["zero"], d["residual (should be 0)"] if not d["zero"] else "")


if __name__ == "__main__":
    main()
