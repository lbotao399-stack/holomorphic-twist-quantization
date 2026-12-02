"""Glueball pair frak f_A frak f_B: per-diagram finite parts at g^2 (channel L,V; emax 2) and g^3 (channel L,V,V;
emax 1), with the quartic gluon vertex.  Off-shell lambdabar kept.  -> out/g3_ff.json"""
import itertools, json, sys, time
import pdiag as P, mext
sys.path.insert(0, str(P.ROOT / "stage25"))
import run_s1 as RS
MD, B = P.MD, P.B
gg, g3, gh, g4, D0 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), mext.four_gluon(), MD.delta0()
ORD = [gg, g3, gh, g4]

def seqs(order, delta=False):
    out = []
    for L in range(0, order + 1):
        for s in itertools.product(ORD, repeat=L):
            s = list(s)
            if sum(v.order for v in s) + (1 if delta else 0) > order:
                continue
            if delta:
                out += [s[:q] + [D0] + s[q:] for q in range(len(s) + 1)]
            else:
                out.append(s)
    return out

def run(X, ext, order, emax, delta=False, flip=False):
    res = {}
    for s in seqs(order, delta):
        st = P.run_seq(X, s, ext, order, emax)
        for lab, ent in st.items():
            fp = P.finite_poly(ent, ext)
            for ck, e in fp.items():
                if flip: e = -e
                key = "|".join(v.name for v in s) + " :: " + ",".join(lab[0]) + " :: " + str(lab[1])
                res.setdefault(key, {})[json.dumps(ck)] = str(e)
    return res

if __name__ == "__main__":
    ops = RS.operators(); E, O = ops["ff"]["E"], ops["ff"]["O"]
    out = {}
    t0 = time.time()
    out["g2_LV"] = run(E, [("L", 0, "C"), ("V", 1, "D")], 2, 2)
    print("g2", time.time() - t0, flush=True)
    ext3 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
    out["g3_LVV"] = run(E, ext3, 3, 1)
    print("g3", time.time() - t0, flush=True)
    out["g3_LVV_D0"] = run(O, ext3, 3, 1, delta=True)
    print("g3 D0", time.time() - t0, flush=True)
    json.dump(out, open(P.HERE / "out" / "g3_ff.json", "w"), indent=0)
    print("done", time.time() - t0)
