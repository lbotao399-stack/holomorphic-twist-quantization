"""Order g^2 and g^3 per-diagram finite parts (BPS sector, off-shell lambdabar kept) for
   f1 : single letter frak f_B            channels (L,V) at g^2 (emax 1) and g^3 (emax 0)
   cf : c^A frak f_B (O(xi) and O(xi^2))  channels (L,c) g^2, (L,L) g^2 xi^2, (L,V,c) g^3 (O(xi), O(xi^2))
Writes out/g3_<op>.json : {channel: {diagram label: {colour key: expr}}}"""
import itertools, json, sys, time
import sympy as sp
import pdiag as P
sys.path.insert(0, str(P.ROOT / "stage25"))
import run_s1 as RS
MD, B = P.MD, P.B
gg, g3, gh, D0, MIX = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0(), MD.mixing()
ORD = [gg, g3, gh]

def seqs(nmax, delta=False, xi2=False):
    out = []
    for L in range(0, nmax + 1):
        for s in itertools.product(ORD, repeat=L):
            s = list(s)
            if xi2:
                for p in range(len(s) + 1):
                    t = s[:p] + [MIX] + s[p:]
                    if delta:
                        out += [t[:q] + [D0] + t[q:] for q in range(len(t) + 1)]
                    else:
                        out.append(t)
            elif delta:
                out += [s[:q] + [D0] + s[q:] for q in range(len(s) + 1)]
            else:
                out.append(s)
    return out

def run(X, ext, order, emax, nmax, delta=False, xi2=False, flip=False):
    res = {}
    for s in seqs(nmax, delta, xi2):
        if sum(v.order for v in s) > order:
            continue
        st = P.run_seq(X, s, ext, order, emax)
        for lab, ent in st.items():
            fp = P.finite_poly(ent, ext)
            for ck, e in fp.items():
                if flip: e = -e
                key = "|".join(v.name for v in s) + " :: " + ",".join(lab[0]) + " :: " + str(lab[1])
                res.setdefault(key, {})[json.dumps(ck)] = str(e)
    return res

if __name__ == "__main__":
    which = sys.argv[1]
    out = {}
    t0 = time.time()
    if which == "f1":
        X = B.Vertex("Ef", MD.E_f("B"), 0)
        out["g2_L"] = run(X, [("L", 0, "C")], 2, 1, 2)
        print("g2", time.time() - t0, flush=True)
        out["g3_LV"] = run(X, [("L", 0, "C"), ("V", 1, "D")], 3, 0, 2)
        print("g3", time.time() - t0, flush=True)
    elif which == "cf":
        ops = RS.operators(); E, O = ops["cf"]["E"], ops["cf"]["O"]
        out["g2_Lc"] = run(E, [("L", 0, "C"), ("c", 1, "D")], 2, 1, 2)
        out["g2_Lc_D0"] = run(O, [("L", 0, "C"), ("c", 1, "D")], 2, 1, 1, delta=True, flip=True)
        print("g2", time.time() - t0, flush=True)
        out["g2_LL_xi2"] = run(E, [("L", 0, "C"), ("L", 1, "D")], 2, 2, 2, xi2=True)
        print("g2 xi2", time.time() - t0, flush=True)
        ext3 = [("L", 0, "C"), ("V", 1, "D"), ("c", 2, "E")]
        out["g3_LVc"] = run(E, ext3, 3, 0, 3)
        print("g3", time.time() - t0, flush=True)
        out["g3_LVc_D0"] = run(O, ext3, 3, 0, 2, delta=True, flip=True)
        print("g3 D0", time.time() - t0, flush=True)
    json.dump(out, open(P.HERE / "out" / f"g3_{which}.json", "w"), indent=0)
    print("done", time.time() - t0)
