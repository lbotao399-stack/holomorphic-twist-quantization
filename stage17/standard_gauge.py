"""Stage 17: one-loop graphs of the ORIGINAL theory in the standard gauge, with gauge-covariant operator letters.

Engine of stage 12: N=1 SYM + adjoint chiral multiplet + cubic superpotentials, 40 coordinates per mode,
gauge Psi = tr c'(d.V + iD), all fields in the loop, cutoff, marked edge.  New here: the operator letters
are the gaugino field lambda-bar_{dot a} itself and the holomorphic gauge field A_a that sits in D_a.

 (T) triangles (two letters -> two letters), class mode, derivative patterns of total order <= 2:
     for every ordered pair of {c, b, g, be, lb1, lb2} containing a gaugino field:   physical = holomorphic ?
 (B) bubbles (two letters -> one letter; operator and one cubic vertex), class mode, total order <= 2:
     for every ordered pair of {c, b, g, be, lb1, lb2, A1, A2}:   is the class zero ?   is the numerator zero ?
 (A) triangles with a gauge-field letter, class mode, no extra derivative: the classes (data; they enter the
     terms of Q_1 O with three external legs, together with the box graphs, which are not computed here).
"""
import sys, os, json, time, itertools
from covletters import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))

PATS = {0: [((), ())], 1: [((k,), ()) for k in (0, 1)] + [((), (k,)) for k in (0, 1)],
        2: [((0, 0), ()), ((0, 1), ()), ((1, 1), ()), ((), (0, 0)), ((), (0, 1)), ((), (1, 1)),
            ((0,), (0,)), ((0,), (1,)), ((1,), (0,)), ((1,), (1,))]}
LETTER_ROW = {"vector": {7: "c", 6: "b"}, "chiral": {4: "g", 7: "be"}}


def bubble(su, X, Y, dX=(), dY=()):
    """the two-letter -> one-letter graph: returns (raw, cls)
       raw: {external coordinate name: (rational part, coefficient of log 2)}   all external fields and antifields
       cls: {letter: (rational part, coefficient of log 2)}                       after rho on the external leg"""
    S, Se, md = su.S, su.Se, su.md
    x = su.extra_vertices()
    O = su.operator(X, Y, dX, dY)
    DG = {e: su.DG[("G0", e)] for e in (1, 3)}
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
    nonzero_numerator = any(bool(pol) for pol in parts.values())
    rect = md.rectangular(su.ds, "pip", "-p0")
    raw, cls = {}, {}
    for mono, (rat, l2) in out.items():
        ext = [g for g in mono if md.mode_of(g) == "-p0"]
        assert len(ext) == 1 and len(mono) == 2, mono
        A = ext[0] % NP
        raw[ALLNAMES[A]] = (rat, l2)
        for name, idxs in BLOCKS:
            if A in idxs:
                col = rect[name].get(idxs.index(A), {})
                for h, L in LETTER_ROW[name].items():
                    if h in col:
                        r0, l0 = cls.get(L, (Poly(), Poly()))
                        cls[L] = (r0 + rat * col[h], l0 + l2 * col[h])
    cls = {L: v for L, v in cls.items() if v[0] or v[1]}
    return raw, cls, nonzero_numerator


if __name__ == "__main__":
    t0, log = time.time(), {}
    su = get_setup(True)
    SIX = ["c", "b", "g", "be", "lb1", "lb2"]
    # ---------------- (T)
    rows, okT = {}, True
    for X, Y in itertools.product(SIX, repeat=2):
        if not ({X, Y} & {"lb1", "lb2"}):
            continue
        same_all, nolog, nz = True, True, 0
        for order in (0, 1, 2):
            for dX, dY in PATS[order]:
                ph, _, _ = su.local(X, Y, "phys", True, dX, dY)
                ho, _, _ = su.local(X, Y, "hol", True, dX, dY)
                same = set(ph) == set(ho) and all(not (ph[m_][0] - ho[m_][0]) and not (ph[m_][1] - ho[m_][1]) for m_ in ph)
                same_all, nolog, nz = same_all and same, nolog and all(not v[1] for v in ph.values()), nz + (1 if ph else 0)
        rows[f"{X},{Y}"] = {"physical = holomorphic (15 patterns)": same_all, "no log(3/2)": nolog, "patterns with a non-zero class": nz}
        okT = okT and same_all
        print("T", X, Y, rows[f"{X},{Y}"], f"[{time.time() - t0:.0f}s]", flush=True)
    log["(T) triangles with a gaugino field as operator letter"] = rows
    log["(T) all 20 ordered pairs, 15 derivative patterns each: physical triangle = holomorphic triangle"] = okT
    # ---------------- (B)
    rowsB, zero_cls, zero_num = {}, True, True
    for X, Y in itertools.product(ALL, repeat=2):
        entry = {}
        for order in (0, 1, 2):
            for dX, dY in PATS[order]:
                raw, cls, nzn = bubble(su, X, Y, dX, dY)
                zero_num = zero_num and not nzn
                if raw or cls or nzn:
                    entry[f"dX={list(dX)} dY={list(dY)}"] = {"numerator not identically zero": nzn,
                        "raw": {k: [repr(v[0]), repr(v[1])] for k, v in raw.items()},
                        "class": {k: [repr(v[0]), repr(v[1])] for k, v in cls.items()}}
                    zero_cls = zero_cls and not cls
        if entry:
            rowsB[f"{X},{Y}"] = entry
        print("B", X, Y, "non-zero patterns:", len(entry), "| with a class:", sum(1 for v in entry.values() if v["class"]), f"[{time.time() - t0:.0f}s]", flush=True)
    log["(B) bubbles: pairs and patterns with a non-zero numerator or result"] = rowsB
    log["(B) all 64 ordered pairs, 15 derivative patterns each: the class of the two-letter -> one-letter graph is zero"] = zero_cls
    log["(B) ... and the numerators vanish identically"] = zero_num
    # ---------------- (A)
    rowsA = {}
    for X, Y in itertools.product(ALL, repeat=2):
        if not ({X, Y} & {"A1", "A2"}):
            continue
        ph, _, _ = su.local(X, Y, "phys", True)
        rowsA[f"{X},{Y}"] = {su.word(m_): {"rational": repr(v[0]), "log(3/2)": repr(v[1])} for m_, v in ph.items()}
        print("A", X, Y, rowsA[f"{X},{Y}"], f"[{time.time() - t0:.0f}s]", flush=True)
    log["(A) triangles with a gauge-field letter: class of the two-letter output (b_i, c_i: holomorphic momenta of the two external legs)"] = rowsA
    for k, v in log.items():
        if not isinstance(v, dict):
            print(k, ":", v, flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "standard_gauge.json"), "w"), indent=1, default=str)
