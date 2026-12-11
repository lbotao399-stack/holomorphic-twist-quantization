#!/usr/bin/env python3
"""Stage 38 / deriv_g3 / ghost: the engine on the GHOST channels of s_1((d^dA f_A)(d^dB f_B)) at Phi^dd = 0.
order 2: channel (c, V); order 3: channel (c, V, V).  Same insertion, vertices (incl. the ghost-gluon vertex), sequences
and emax as run_pat.py (the emax is raised by one: a ghost channel carries one more momentum than the lb channel).
Usage: python3 run_ghost.py <order> <dA> <dB>  -> ghost/out/gh<order>_<dA>_<dB>.json"""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import lib38 as T   # noqa: E402

L = T.L
OUT = Path(__file__).resolve().parent / "out"


def parse(s):
    return () if s == "-" else tuple(int(c) for c in s)


def machinery_control():
    """positive control of the external-ghost path: Stage 36 c^A frak f_B, channel (Lambda, c) at g^2 (5 graphs)"""
    sys.path.insert(0, str(L.ROOT / "stage25"))
    import run_s1 as RS
    E = RS.operators()["cf"]["E"]
    res = L.run_family(E, L.sequences(T.ORD, 2), [("L", 0, "C"), ("c", 1, "E")], 2, 1)
    nz = sum(1 for ent in res.values() for ck, v in ent.items() if str(v.get("fin", "0")) not in ("0", ""))
    ref = json.load(open(L.OUT / "cf_offshell.json"))["g2_Lc"]
    same = sorted(res) == sorted(ref) and all(res[k] == ref[k] for k in res)
    print("machinery control (c f, (Lambda, c), g^2): graphs", len(res), "nonzero entries", nz, "identical to Stage 36:", same)
    json.dump(dict(graphs=len(res), nonzero_entries=nz, identical_to_stage36=same), open(OUT / "gh_machinery_control.json", "w"))


if __name__ == "__main__":
    if sys.argv[1] == "control":
        machinery_control()
        sys.exit(0)
    order = int(sys.argv[1])
    dA, dB = parse(sys.argv[2]), parse(sys.argv[3])
    m = len(dA) + len(dB)
    t0 = time.time()
    if order == 2:
        ext, emax, nseq = [("c", 0, "C"), ("V", 1, "D")], 3 + m, 2
    else:
        ext, emax, nseq = [("c", 0, "C"), ("V", 1, "D"), ("V", 2, "E")], 2 + m, 3
    X = T.E_ff(dA, dB)
    out = {"E": L.run_family(X, L.sequences(T.ORD, nseq), ext, order, emax)}
    print("E", len(out["E"]), round(time.time() - t0, 1), flush=True)
    Oop = T.O_ff(dA, dB)
    out["D0"] = L.run_family(Oop, L.sequences(T.ORD, nseq - 1, extra=T.D0), ext, order, emax)
    print("D0", len(out["D0"]), round(time.time() - t0, 1), flush=True)
    nz = sum(1 for fam in out.values() for ent in fam.values() for ck, v in ent.items()
             if str(v.get("fin", "0")) not in ("0", "") or str(v.get("pole", "0")) not in ("0", ""))
    out["n_nonzero_entries"] = nz
    name = f"gh{order}_{sys.argv[2]}_{sys.argv[3]}.json"
    json.dump(out, open(OUT / name, "w"), indent=0)
    print("done", name, "graphs E/D0:", len(out["E"]), len(out["D0"]), "nonzero entries:", nz, round(time.time() - t0, 1), flush=True)
