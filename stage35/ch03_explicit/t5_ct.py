"""Pole parts (MS-bar singular counterterms, O^CT = -pole) of the one-loop graphs of O = frak f_A frak f_B,
per diagram: channel (V,V) at g^2 (emax 2) and (V,V,V) at g^3 (emax 1), with the quartic gluon vertex.
-> out/ct_ff.json {channel: {diagram: {colour key: pole expr (units 1/(16 pi^2 eps))}}}"""
import itertools, json, sys, time
import pdiag as P, mext
sys.path.insert(0, str(P.ROOT / "stage25"))
import run_s1 as RS
MD, B = P.MD, P.B
gg, g3, gh, g4 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), mext.four_gluon()
ORD = [gg, g3, gh, g4]

def run(X, ext, order, emax):
    res = {}
    for L in range(0, order + 1):
        for s in itertools.product(ORD, repeat=L):
            s = list(s)
            if sum(v.order for v in s) > order:
                continue
            st = P.run_seq(X, s, ext, order, emax)
            for lab, ent in st.items():
                fp = P.finite_poly(ent, ext, part="pole")
                for ck, e in fp.items():
                    key = "|".join(v.name for v in s) + " :: " + ",".join(lab[0]) + " :: " + str(lab[1])
                    res.setdefault(key, {})[json.dumps(ck)] = str(e)
    return res

if __name__ == "__main__":
    O = RS.operators()["ff"]["O"]
    out = {}
    t0 = time.time()
    out["g2_VV"] = run(O, [("V", 0, "C"), ("V", 1, "D")], 2, 2)
    print("g2", time.time() - t0, flush=True)
    out["g3_VVV"] = run(O, [("V", 0, "C"), ("V", 1, "D"), ("V", 2, "E")], 3, 1)
    print("g3", time.time() - t0, flush=True)
    json.dump(out, open(P.HERE / "out" / "ct_ff.json", "w"), indent=0)
    print("done", time.time() - t0)
