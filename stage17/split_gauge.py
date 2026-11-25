"""Stage 17: the same one-loop graphs of the ORIGINAL theory in the SPLIT gauge.

Same theory, same vertices (the full gauge-fixed cubic interaction, 40 coordinates per mode), same cutoff and
the same scalar heat kernel as in standard_gauge.py; only the gauge-fixing operator on the propagators is
        G_split = iota dbar^* p + q^2 h'           ([Q, G_split] = q^2, as for the standard G_0 = q^2 H_0^{-1}),
so that every field of the original theory still runs in the loop: the cohomology components with the
holomorphic propagator, the acyclic components with the constant matrix h'.

 (T) triangles, class mode, all 64 ordered pairs of {c, b, g, be, lb1, lb2, A1, A2}, derivative patterns of
     total order <= 1:   split-gauge physical triangle = holomorphic triangle ?   (for a gauge-field letter the
     holomorphic triangle is zero)
 (B) bubbles (two letters -> one letter), the same pairs and patterns: class zero ?
"""
import sys, os, json, time, itertools
from covletters import *
from standard_gauge import PATS, LETTER_ROW
OUTDIR = os.path.dirname(os.path.abspath(__file__))


def add_gauge(su, key):
    for e in (1, 2, 3):
        if (key, e) not in su.DG:
            T, _ = su.md.lifted(su.ds, key, ["k%d" % e, "-k%d" % e])
            su.DG[(key, e)] = su.S.derivation(T, 1)


def triangle(su, X, Y, gkey, dX=(), dY=()):
    """the triangle of Setup.triangle with the full physical vertices and the gauge-fixing operator gkey"""
    S, Se = su.S, su.Se
    I1, I2 = su.vertices("phys", True)
    O = su.operator(X, Y, dX, dY)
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
            a, b = su.table.integrate(N, c_)
            r0, l0 = res.get(mono, (Poly(), Poly()))
            res[mono] = (r0 + a, l0 + b)
    return {m_: v for m_, v in res.items() if v[0] or v[1]}, {c_: len(pol) for c_, pol in W.items()}


def bubble(su, X, Y, gkey, dX=(), dY=()):
    S, Se, md = su.S, su.Se, su.md
    x = su.extra_vertices()
    O = su.operator(X, Y, dX, dY)
    DG = {e: su.DG[(gkey, e)] for e in (1, 3)}
    D0 = {e: Se[e].laplacian(1) for e in (1, 3)}
    parts = {3: D0[3](cross_propagator(S, Se[1], DG[1], O, x["I0"])),
             1: self_propagator(S, Se[3], DG[3], cross_bracket(S, Se[1], O, x["I0"]))}
    out = {}
    for c_, pol in parts.items():
        for mono, N in pol.items():
            N = N if isinstance(N, Poly) else Poly.const(N)
            a, b = su.table.integrate_bubble(N, (1, 3), c_)
            r0, l0 = out.get(mono, (Poly(), Poly()))
            out[mono] = (r0 + a, l0 + b)
    out = {m_: v for m_, v in out.items() if v[0] or v[1]}
    rect = md.rectangular(su.ds, "pip", "-p0")
    cls = {}
    for mono, (rat, l2) in out.items():
        ext = [g for g in mono if md.mode_of(g) == "-p0"]
        A = ext[0] % NP
        for name, idxs in BLOCKS:
            if A in idxs:
                col = rect[name].get(idxs.index(A), {})
                for h, L in LETTER_ROW[name].items():
                    if h in col:
                        r0, l0 = cls.get(L, (Poly(), Poly()))
                        cls[L] = (r0 + rat * col[h], l0 + l2 * col[h])
    return out, {L: v for L, v in cls.items() if v[0] or v[1]}, any(bool(p) for p in parts.values())


if __name__ == "__main__":
    t0, log = time.time(), {}
    su = get_setup(True)
    add_gauge(su, "Gsplit")
    rows, okT, okB, nologT = {}, True, True, True
    for X, Y in itertools.product(ALL, repeat=2):
        same_all, nz, bub_cls, bub_num, nolog = True, 0, 0, 0, True
        for order in (0, 1):
            for dX, dY in PATS[order]:
                sp_, sizes = triangle(su, X, Y, "Gsplit", dX, dY)
                ho, _, _ = su.local(X, Y, "hol", True, dX, dY)
                same = set(sp_) == set(ho) and all(not (sp_[m_][0] - ho[m_][0]) and not (sp_[m_][1] - ho[m_][1]) for m_ in sp_)
                same_all, nz = same_all and same, nz + (1 if sp_ else 0)
                nolog = nolog and all(not v[1] for v in sp_.values())
                if not same and "example" not in rows.get(f"{X},{Y}", {}):
                    rows.setdefault(f"{X},{Y}", {})["example"] = {"pattern": f"dX={list(dX)} dY={list(dY)}",
                        "split": {su.word(m_): [repr(v[0]), repr(v[1])] for m_, v in sp_.items()},
                        "holomorphic": {su.word(m_): repr(v[0]) for m_, v in ho.items()}}
                out, cls, nzn = bubble(su, X, Y, "Gsplit", dX, dY)
                bub_cls, bub_num = bub_cls + (1 if cls else 0), bub_num + (1 if nzn else 0)
        rows.setdefault(f"{X},{Y}", {}).update({"triangle: split gauge = holomorphic (5 patterns)": same_all, "triangle: no log(3/2)": nolog,
            "triangle: patterns with a non-zero class": nz, "bubble: patterns with a non-zero class": bub_cls, "bubble: patterns with a non-zero numerator": bub_num})
        okT, okB, nologT = okT and same_all, okB and bub_cls == 0, nologT and nolog
        print(X, Y, rows[f"{X},{Y}"], f"[{time.time() - t0:.0f}s]", flush=True)
    log["pairs"] = rows
    log["split gauge, all 64 ordered pairs (gaugino field and gauge field included), 5 derivative patterns: physical triangle = holomorphic triangle"] = okT
    log["split gauge: no log(3/2) in any class"] = nologT
    log["split gauge: every two-letter -> one-letter graph has zero class"] = okB
    for k, v in log.items():
        if not isinstance(v, dict):
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "split_gauge.json"), "w"), indent=1, default=str)
