"""c^A frak f_B with a holomorphic derivative on the ghost letter (d_{+a} c^A), per diagram:
O(xi) triangles in channel (L, c) and O(xi^2) S_{lambda c'} boxes in channel (L, L), derivative order 0 and 1.
-> out/cf_deriv.json"""
import itertools, json, sys, time
import pdiag as P
sys.path.insert(0, str(P.ROOT / "stage25"))
import run_s1 as RS
MD, B = P.MD, P.B
gg, g3, gh, D0, MIX = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0(), MD.mixing()
ORD = [gg, g3, gh]

def ops(dirs):
    cA = MD.ghost_c("A") if not dirs else [P.deriv(t, dirs) for t in MD.ghost_c("A")]
    E = MD.scaled(MD.product(cA, MD.E_f("B"), "E"), -1)
    return E

def run(X, ext, order, emax, xi2):
    res = {}
    for L in range(0, 3):
        for s in itertools.product(ORD, repeat=L):
            s = list(s)
            ss = [s[:p] + [MIX] + s[p:] for p in range(len(s) + 1)] if xi2 else [s]
            for t in ss:
                st = P.run_seq(X, t, ext, order, emax)
                for lab, ent in st.items():
                    fp = P.finite_poly(ent, ext)
                    for ck, e in fp.items():
                        key = "|".join(v.name for v in t) + " :: " + ",".join(lab[0]) + " :: " + str(lab[1])
                        res.setdefault(key, {})[json.dumps(ck)] = str(e)
    return res

if __name__ == "__main__":
    out = {}
    t0 = time.time()
    log = open(P.HERE / "out" / "t6.log", "w")
    for dirs in [(), (0,), (1,)]:
        X = ops(dirs)
        n = len(dirs)
        out[str(dirs) + " Lc"] = run(X, [("L", 0, "C"), ("c", 1, "D")], 2, 1 + n, False)
        print(dirs, "Lc", time.time() - t0, file=log, flush=True)
        out[str(dirs) + " LL"] = run(X, [("L", 0, "C"), ("L", 1, "D")], 2, n, True)
        print(dirs, "LL", time.time() - t0, file=log, flush=True)
    json.dump(out, open(P.HERE / "out" / "cf_deriv.json", "w"), indent=0)
    print("done", time.time() - t0, file=log, flush=True)
