"""Stage 18: the coordinate types met by the contact lines of the split gauge, and the vertex terms that join them.

Contact line = the part q^2 h' of G_split.  h' is a constant matrix on the 40 coordinates of a mode; a contact
line joins a leg y at one end to a leg z at the other only if h'(y) has a component along the conjugate of z.
Here: (1) the list of these pairs (from h' of the stage-1 splitting, both chiral and vector multiplet);
(2) for the full gauge-fixed cubic vertex of the original theory (stage 12) at generic numerical momenta and
    with every coupling switched on, which pairs of contact types occur together in one vertex term, and the
    type of the third leg;
(3) the alternating graph (contact pair, vertex pair, contact pair, ...) and its cycles.
"""
import sys, os, json, itertools
HERE18 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE18, "..", "stage17"))
from fan_original import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    p, k = MOM[0], MOM[1]
    m3 = neg4(add4(p, k))
    col = {p: (1, 2), k: (2, 3), m3: (3, 1)}
    col.update({neg4(q): (j, i) for q, (i, j) in list(col.items())})
    md = NumModes(col, NP, PARP, NFP)
    S = md.S
    # (1) contact pairs, at the mode k: h' as a column-wise operator; pair (y, conj(w)) for w in h'(y)
    def conj(A):
        return A + NFP if A < NFP else A - NFP
    pairs = set()
    for name, idxs in BLOCKS:
        H = at(ds[name]["hp"], k)
        for j, colj in H.items():
            for i, cf in colj.items():
                if cf:
                    pairs.add(tuple(sorted((ALLNAMES[idxs[j]], ALLNAMES[conj(idxs[i])]))))
    ctypes = sorted({t for pr in pairs for t in pr})
    # (2) vertex co-occurrence
    md.active = [p, k, m3] + [neg4(q) for q in (p, k, m3)]
    dat = build(md)
    V = gauge_fix(S, total_cubic(S, dat, cp, Fr(1), Fr(1)), dat["Psi"])
    want = sorted(md.idx[q] for q in (p, k, m3))
    V = {mono: cf for mono, cf in V.items() if sorted(g // NP for g in mono) == want}
    md.active = list(md.modes)
    co = {}
    for mono in V:
        names = [ALLNAMES[g % NP] for g in mono]
        for a, b in itertools.permutations(range(3), 2):
            if a < b and names[a] in ctypes and names[b] in ctypes:
                third = names[3 - a - b]
                co.setdefault(tuple(sorted((names[a], names[b]))), set()).add(third)
    # (3) alternating cycles: nodes = contact types; walk = line pair then vertex pair, repeatedly
    line = {t: {u for pr in pairs for u in pr if t in pr and (pr[0] != pr[1] or u == t) and (u != t or pr[0] == pr[1])} for t in ctypes}
    for pr in pairs:
        a, b = pr
        line.setdefault(a, set()).add(b); line.setdefault(b, set()).add(a)
    vert = {}
    for (a, b) in co:
        vert.setdefault(a, set()).add(b); vert.setdefault(b, set()).add(a)
    # state = (type, next move); an alternating closed walk exists iff the directed graph on states has a cycle
    states = [(t, mv) for t in ctypes for mv in ("line", "vertex")]
    succ = {(t, "line"): [(u, "vertex") for u in line.get(t, ())] for t in ctypes}
    succ.update({(t, "vertex"): [(u, "line") for u in vert.get(t, ())] for t in ctypes})
    color, cyc = {}, []
    def dfs(s, path):
        color[s] = 1
        for u in succ[s]:
            if color.get(u) == 1 and not cyc:
                cyc.extend(path[path.index(u):] + [u])
            elif not color.get(u):
                dfs(u, path + [u])
        color[s] = 2
    for s in states:
        if not color.get(s):
            dfs(s, [s])
    log = {"contact pairs (types joined by a contact line)": sorted(pairs),
           "contact types": ctypes,
           "vertex terms with two contact-type legs: pair -> types of the third leg": {f"{a} {b}": sorted(v) for (a, b), v in sorted(co.items())},
           "an alternating closed walk exists": bool(cyc), "example closed walk": cyc}
    for k_, v in log.items():
        if isinstance(v, dict):
            print(k_)
            for kk, vv in v.items():
                print("    ", kk, "->", vv)
        else:
            print(k_, ":", v)
    json.dump(log, open(os.path.join(OUTDIR, "contact_types.json"), "w"), indent=1, default=str)
