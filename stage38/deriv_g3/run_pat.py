#!/usr/bin/env python3
"""One-loop BMHV s_1 of (d_+^{dA} frak f_A)(d_+^{dB} frak f_B), letters WITH their nonlinear parts, read off shell
(all components of lambda, V, p).  Usage:
    python3 run_pat.py <order> <dA> <dB>        e.g.  run_pat.py 3 0 -      (d_{+0} on f_A, nothing on f_B)
order 2: channel (Lambda, V),    emax 2 + m,  sequences of length <= 2;
order 3: channel (Lambda, V, V), emax 1 + m,  sequences of length <= 3 (cubic + quartic vertices),
         plus the Delta_0 (x) O double insertion (sequences of length <= 2 with one Delta_0).
-> out/g<order>_<dA>_<dB>.json  {"E": {label: {ck: {fin, pole}}}, "D0": {...}}"""
import json, sys, time
import lib38 as T

L = T.L


def parse(s):
    return () if s == "-" else tuple(int(c) for c in s)


if __name__ == "__main__":
    order = int(sys.argv[1])
    dA, dB = parse(sys.argv[2]), parse(sys.argv[3])
    m = len(dA) + len(dB)
    t0 = time.time()
    if order == 2:
        ext, emax, nseq = T.EXT2, 2 + m, 2
    else:
        ext, emax, nseq = T.EXT3, 1 + m, 3
    X = T.E_ff(dA, dB)
    out = {"E": L.run_family(X, L.sequences(T.ORD, nseq), ext, order, emax)}
    print("E", len(out["E"]), round(time.time() - t0, 1), flush=True)
    Oop = T.O_ff(dA, dB)
    out["D0"] = L.run_family(Oop, L.sequences(T.ORD, nseq - 1, extra=T.D0), ext, order, emax)
    print("D0", len(out["D0"]), round(time.time() - t0, 1), flush=True)
    name = f"g{order}_{sys.argv[2]}_{sys.argv[3]}.json"
    json.dump(out, open(T.OUT / name, "w"), indent=0)
    print("done", name, round(time.time() - t0, 1), flush=True)
