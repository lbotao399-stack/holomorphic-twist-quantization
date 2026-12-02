import sys, glob, re
import sympy as sp
import aggregate as A
for f in sorted(glob.glob("out/pg_*_matter_B.json")):
    r, gs = A.load(f)
    X, Y = r["pair"][0], r["pair"][2]
    print("==", X, Y, "graphs", len(gs), "check", all(r["total_check"].values()))
    for gauge in ("G0", "GS"):
        outs, minus, couplings, logs, divs = {}, False, set(), 0, 0
        n = 0
        for gr in gs:
            if gr["key"][0] != gauge: continue
            n += 1
            for f_, v in gr["terms"].items():
                sp_ = tuple(A.species(x.split("(")[0]) + "(" + x.split("(")[1] for x in f_ if x != "eta")
                outs[sp_] = outs.get(sp_, 0) + 1
                fs = v.free_symbols
                if fs & set(A.bm + A.cm): minus = True
                if A.L32 in fs: logs += 1
                if sp.Symbol("inv_eps") in fs: divs += 1
                for t in sp.Add.make_args(sp.expand(v)):
                    couplings.add(tuple(sp.degree(t, x) for x in (A.g, A.y, A.yb)))
        print("  ", gauge, "graphs", n, "minus comps", minus, "log terms", logs, "1/eps terms", divs, "couplings(g,y,yb)", sorted(couplings))
        print("     outputs", sorted(outs))
