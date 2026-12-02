"""g^2 f f -> (lambdabar, V) per diagram with holomorphic derivatives on letter A or B (orders 0, 1, 2).
Fits the per-diagram densities on R_1 and checks them at second order."""
import itertools, sys, time, json
import sympy as sp
import pdiag as P
sys.path.insert(0, str(P.ROOT / "stage25"))
import run_s1 as RS
MD, B, AN = P.MD, P.B, P.AN
ext = [("L", 0, "C"), ("V", 1, "D")]

def E_ff(dA, dB):
    fA = [P.deriv(t, dA) for t in P.lin(MD.f_part("A"))]
    fB = [P.deriv(t, dB) for t in P.lin(MD.f_part("B"))]
    eA = [P.deriv(t, dA) for t in P.lin(MD.E_f("A"))]
    eB = [P.deriv(t, dB) for t in P.lin(MD.E_f("B"))]
    v1 = MD.product(eA, fB, "x"); v2 = MD.product(fA, eB, "y")
    return B.Vertex("E", v1.terms + v2.terms, 0)

def diagram_name(seqnames):
    s = tuple(seqnames)
    return {("gg", "gg"): "tri_gg", ("gg", "3g"): "tri_3g", ("3g", "gg"): "tri_3g"}.get(s, "other:" + "-".join(s))

def run(dA, dB):
    X = E_ff(dA, dB)
    emax = 2 + len(dA) + len(dB)
    res = {}
    for L in range(1, 3):
        for seq in itertools.product(RS.ORD, repeat=L):
            st = P.run_seq(X, list(seq), ext, 2, emax)
            for lab, ent in st.items():
                fp = P.finite_poly(ent, ext)
                for ck, e in fp.items():
                    if ck[1]:          # one-site colour structure (delta pair): not a two-site class
                        continue
                    e = P.on_shell(e, ext)
                    if e == 0: continue
                    k = (diagram_name([v.name for v in seq]), json.dumps(ck))
                    res[k] = sp.expand(res.get(k, 0) + e)
    return res

if __name__ == "__main__":
    out = {}
    t0 = time.time()
    pats = [((), ()), ((), (0,)), ((), (1,)), ((0,), ()), ((1,), ()), ((), (0, 0)), ((), (0, 1)), ((0,), (0,)), ((0, 0), ()), ((0, 1), ())]
    for dA, dB in pats:
        r = run(dA, dB)
        out[str((dA, dB))] = {str(k): str(v) for k, v in r.items()}
        print((dA, dB), "%.1fs" % (time.time() - t0), flush=True)
        for k, v in r.items():
            kap, gauge, ok, rest = AN.gauge_to_f(v, 1)
            print("   ", k[0], k[1], "f-form", ok, "rest", rest, "kappa", sp.factor(kap))
    json.dump(out, open(P.HERE / "out" / "ff_deriv_perdiag.json", "w"), indent=1)
