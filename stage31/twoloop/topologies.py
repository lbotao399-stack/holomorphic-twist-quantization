#!/usr/bin/env python3
"""Stage 31, two loops: all connected two-loop graphs that use the three letters of O = tr(X0 X1 X2 Z) once each
(Z a spectator at p0), with cubic and quartic interaction vertices and two external legs E (p1), E' (p2), and their
planar (leading-colour) embeddings.

Counting.  O has three internal darts, a cubic vertex 3, a quartic 4; two external darts sit on interaction vertices.
With L = 2:  I = V - 1 + L,  2I + 2 = 3 + 3 n3 + 4 n4  =>  n3 + 2 n4 = 3:  (n3, n4) = (3, 0) or (1, 1).
Every perfect matching of the remaining darts is generated; kept are the connected ones without a bridge (a bridge
is a tree branch on an external leg, or a one-loop dressing of a one-loop subgraph: see README §4) and without a
self-loop (a tadpole: zero by colour, f^{abb} = 0).  Isomorphic graphs (relabelling interaction vertices of the same
valence) are identified.

Planar embeddings.  Ribbon graph with darts, alpha = edge involution, sigma = cyclic order at each vertex; an extra
vertex oo carries the three external legs.  Double-line colours: a dart d has (row, col) = (F(sigma^-1 d), F(d)),
F constant on the orbits of alpha.sigma (the faces).  O has the fixed order X0 -> X1 -> X2 -> Z, colours of the
external darts are fixed: E = (0,1), E' = (1,2), Z = (2,0) (as in stage24/q2_fan.py).  Kept: genus 0 (then there
are exactly two inner faces, N^2) and external faces consistent with these colours.  Inner faces get labels 3, 4.

Usage: python3 topologies.py   (prints the list; imported by graphs.py)
"""
import itertools


def perfect_matchings(darts):
    if not darts:
        yield []
        return
    a = darts[0]
    for i in range(1, len(darts)):
        b = darts[i]
        rest = darts[1:i] + darts[i + 1:]
        for m in perfect_matchings(rest):
            yield [(a, b)] + m


def connected(vertices, edges):
    adj = {v: set() for v in vertices}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    seen, stack = set(), [vertices[0]]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        stack += list(adj[x] - seen)
    return seen == set(vertices)


def has_bridge(vertices, edges):
    for i in range(len(edges)):
        if not connected(vertices, edges[:i] + edges[i + 1:]):
            return True
    return False


def abstract_graphs():
    """list of dicts: vertices {name: valence}, edges [(dart, dart)], darts per vertex, externals"""
    out = []
    for n3, n4 in ((3, 0), (1, 1)):
        inter = [f"a{i}" for i in range(n3)] + [f"w{i}" for i in range(n4)]
        val = {v: (3 if v.startswith("a") else 4) for v in inter}
        seen_keys = set()
        # place E and E' on interaction vertices (possibly the same one)
        for vE, vE2 in itertools.product(inter, repeat=2):
            darts = [("O", "X0"), ("O", "X1"), ("O", "X2")]
            ext = {}
            for v in inter:
                k = val[v] - (v == vE) - (v == vE2)
                if k < 0:
                    break
                darts += [(v, j) for j in range(k)]
            else:
                ext = {"E": vE, "E'": vE2}
                for m in perfect_matchings(darts):
                    edges = [(a[0], b[0]) for a, b in m]
                    if any(u == v for u, v in edges):
                        continue
                    verts = ["O"] + inter
                    if not connected(verts, edges) or has_bridge(verts, edges):
                        continue
                    # canonical form under permutations of interaction vertices of equal valence
                    keys = []
                    a_s = [v for v in inter if v.startswith("a")]
                    w_s = [v for v in inter if v.startswith("w")]
                    for pa in itertools.permutations(a_s):
                        for pw in itertools.permutations(w_s):
                            ren = dict(zip(a_s, pa)) | dict(zip(w_s, pw)) | {"O": "O"}
                            # O darts are labelled by letter; other darts by vertex only
                            E = []
                            for (a, b) in m:
                                x = ren[a[0]] + (a[1] if a[0] == "O" else "")
                                y = ren[b[0]] + (b[1] if b[0] == "O" else "")
                                E.append(tuple(sorted((x, y))))
                            keys.append((tuple(sorted(E)), ren[ext["E"]], ren[ext["E'"]]))
                    key = min(keys)
                    if key in seen_keys:
                        continue
                    seen_keys.add(key)
                    out.append({"n3": n3, "n4": n4, "inter": inter, "val": val, "matching": m, "ext": ext, "key": key})
    return out


def embeddings(G):
    """planar embeddings of graph G: list of dicts with dart colours.  Darts: ('O','X0') ... ('v', j), ('v','E'),
    ('v',"E'"), ('O','Z'); the oo vertex has darts ('oo','E'), ('oo',"E'"), ('oo','Z')."""
    inter, val = G["inter"], G["val"]
    source_darts = sorted(dart for pair in G["matching"] for dart in pair if dart[0] == "O")
    darts_at = {"O": G.get("source_order", source_darts + [("O", "Z")])}
    for v in inter:
        ds = []
        k = val[v] - (G["ext"]["E"] == v) - (G["ext"]["E'"] == v)
        ds += [(v, j) for j in range(k)]
        if G["ext"]["E"] == v:
            ds.append((v, "E"))
        if G["ext"]["E'"] == v:
            ds.append((v, "E'"))
        darts_at[v] = ds
    darts_at["oo"] = [("oo", "E"), ("oo", "E'"), ("oo", "Z")]
    alpha = {}
    for a, b in G["matching"]:
        alpha[a], alpha[b] = b, a
    for x in ("E", "E'"):
        d = (G["ext"][x], x)
        alpha[d], alpha[("oo", x)] = ("oo", x), d
    alpha[("O", "Z")], alpha[("oo", "Z")] = ("oo", "Z"), ("O", "Z")
    nV = len(darts_at)
    nE = len(alpha) // 2
    results = []

    def cyclic_orders(ds):
        first, rest = ds[0], ds[1:]
        for p in itertools.permutations(rest):
            yield [first] + list(p)

    order_choices = [list(cyclic_orders(darts_at[v])) for v in inter] + [list(cyclic_orders(darts_at["oo"]))]
    for choice in itertools.product(*order_choices):
        sigma = {}
        orders = {"O": darts_at["O"]}
        for v, ordv in zip(inter + ["oo"], choice):
            orders[v] = ordv
        for v, ordv in orders.items():
            for i, d in enumerate(ordv):
                sigma[d] = ordv[(i + 1) % len(ordv)]
        perm = {d: alpha[sigma[d]] for d in sigma}
        face, nF = {}, 0
        for d in perm:
            if d in face:
                continue
            x = d
            while x not in face:
                face[x] = nF
                x = perm[x]
            nF += 1
        if nV - nE + nF != 2:
            continue
        sinv = {b: a for a, b in sigma.items()}
        colour = {d: (face[sinv[d]], face[d]) for d in sigma}
        want = {("O", "Z"): (2, 0), (G["ext"]["E"], "E"): (0, 1), (G["ext"]["E'"], "E'"): (1, 2)}
        label, ok = {}, True
        for d, (r, c) in want.items():
            for f, lab in ((colour[d][0], r), (colour[d][1], c)):
                if label.get(f, lab) != lab:
                    ok = False
                label[f] = lab
        if not ok or len(set(label.values())) != len(label):
            continue
        inner = [f for f in range(nF) if f not in label]
        assert len(inner) == 2
        for i, f in enumerate(inner):
            label[f] = 3 + i
        col = {d: (label[r], label[c]) for d, (r, c) in colour.items() if d[0] != "oo"}
        results.append({"orders": {v: o for v, o in orders.items() if v != "oo"}, "colour": col})
    return results


def describe(G):
    s = []
    for a, b in G["matching"]:
        s.append(f"{a[0]}{a[1] if a[0] == 'O' else ''}-{b[0]}{b[1] if b[0] == 'O' else ''}")
    return f"n3={G['n3']} n4={G['n4']} lines[{', '.join(s)}] E@{G['ext']['E']} E'@{G['ext']['E\'']}"


if __name__ == "__main__":
    gs = abstract_graphs()
    print(len(gs), "bridgeless tadpole-free graphs")
    for G in gs:
        em = embeddings(G)
        print(describe(G), " planar embeddings:", len(em))
