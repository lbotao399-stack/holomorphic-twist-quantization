"""Stage 19: Q_1 of the original theory along the path of gauges  G_0 (standard) -> G_mid -> G_split  of Lemma 3.4
(paper: Lemma lem:gauges; Theorem thm:path), evaluated by the graphs of the original theory at intermediate gauges.

For t in {0, 1/2, 1} on each leg, the one-loop triangles of Stage 12 (full physical vertices, cutoff, marked edge)
are computed with the propagator of G_t on the two unmarked edges, for all 16 ordered pairs of letters, class mode
(external legs restricted to the letters, momenta on the cone).  Check: the class is the same at every point of the
path and equals the holomorphic table.  At the raw level the answers differ along the path (regulator-dependent
terms); the class is the gauge-invariant content, the raw difference is the conjugation by the transport.
"""
import sys, os, json, time, itertools
HERE19 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE19, "..", "stage12"))
import entries
from entries import *
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def add_path_gauges(su):
    """G_mid = Pi G0 Pi + (1-Pi) G0 (1-Pi); the straight legs at t = 1/2"""
    for name in ("vector", "chiral"):
        d = su.ds[name]
        Pi = sp.expand(d["iotap"] * d["pip"])
        One = sp.eye(Pi.shape[0])
        G0 = d["G0"]
        Gmid = (Pi * G0 * Pi + (One - Pi) * G0 * (One - Pi)).applyfunc(sp.expand)
        d["Gmid"] = Gmid
        d["Gleg1"] = ((G0 + Gmid) / 2).applyfunc(sp.expand)
        d["Gleg2"] = ((Gmid + d["Gsplit"]) / 2).applyfunc(sp.expand)
    for key in ("Gmid", "Gleg1", "Gleg2", "Gsplit"):
        for e in (1, 2, 3):
            if (key, e) not in su.DG:
                T, _ = su.md.lifted(su.ds, key, ["k%d" % e, "-k%d" % e])
                su.DG[(key, e)] = su.S.derivation(T, 1)


def triangle_class(su, X, Y, gkey):
    S, Se = su.S, su.Se
    I1, I2 = su.vertices("phys", True)
    O = su.operator(X, Y)
    DG = {e: su.DG[(gkey, e)] for e in (1, 2, 3)}
    T1P = cross_propagator(S, Se[1], DG[1], O, I1)
    T1K = cross_bracket(S, Se[1], O, I1)
    UPP = cross_propagator(S, Se[3], DG[3], T1P, I2)
    UKP = cross_propagator(S, Se[3], DG[3], T1K, I2)
    UPK = cross_bracket(S, Se[3], T1P, I2)
    W = {1: self_propagator(S, Se[2], DG[2], UKP), 2: Se[2].laplacian(1)(UPP), 3: self_propagator(S, Se[2], DG[2], UPK)}
    res = {}
    for c_, pol in W.items():
        for mono, N in pol.items():
            N = N if isinstance(N, Poly) else Poly.const(N)
            a_, b_ = su.table.integrate(N, c_)
            r0, l0 = res.get(mono, (Poly(), Poly()))
            res[mono] = (r0 + a_, l0 + b_)
    return {m_: v for m_, v in res.items() if v[0] or v[1]}


if __name__ == "__main__":
    t0, log = time.time(), {}
    su = get_setup(True)
    for key in ("G0",):
        for e in (1, 2, 3):
            if (key, e) not in su.DG:
                T, _ = su.md.lifted(su.ds, key, ["k%d" % e, "-k%d" % e])
                su.DG[(key, e)] = su.S.derivation(T, 1)
    add_path_gauges(su)
    print(f"setup [{time.time() - t0:.0f}s]", flush=True)
    path = ["G0", "Gleg1", "Gmid", "Gleg2", "Gsplit"]
    rows, all_same, nolog_end = {}, True, True
    for X, Y in itertools.product(LETTERS, repeat=2):
        ho, _, _ = su.local(X, Y, "hol", True)
        cls = {g: triangle_class(su, X, Y, g) for g in path}
        same = {g: set(cls[g]) == set(ho) and all(not (cls[g][m_][0] - ho[m_][0]) and not cls[g][m_][1] for m_ in cls[g]) for g in path}
        rows[f"{X},{Y}"] = same
        all_same = all_same and all(same.values())
        print(X, Y, same, f"[{time.time() - t0:.0f}s]", flush=True)
    log["pairs: class at G0, (G0+Gmid)/2, Gmid, (Gmid+Gsplit)/2, Gsplit equals the holomorphic class"] = rows
    log["all 16 pairs, all five points of the path: one-loop class = holomorphic table"] = all_same
    print(list(log.items())[-1], flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "gauge_path_classes.json"), "w"), indent=1, default=str)
