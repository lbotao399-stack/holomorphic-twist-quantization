#!/usr/bin/env python3
"""Original unrestricted Feynman-parameter Wick enumeration.

Verbatim FPRing.evaluate from stage26/fp.py at the common ancestor
c73b405ef38a0dd90b6e3d5e982b6d0fd74729f1.  This file stores original
graph rules, not amplitudes or a result checkpoint. exact_fp_engine
loads its source into the current fp namespace, replaces the two
floating primitives by exact ones, and instruments its degree checks.

The later upstream engine fuses integration with a logarithmic-degree
filter. That filter is useful for its specified class but would omit
the shifted-denominator terms retained in the unrestricted exact engine.
Keeping this original enumerator makes those separate scopes explicit
and preserves every previously recorded exact source hash.
"""

def evaluate(self, terms, legs, lines, assign, externals, results):
    E = self.E
    L = len(terms) - 1
    Pin = [0] * E.NE
    ell = [(1, [0] * E.NE)]

    def ecoef(ei):
        spec = externals[ei][1]
        if isinstance(spec, int):
            cs = [0] * E.NE
            cs[spec] = 1
            return cs
        return list(spec)
    for vi in range(1, L + 1):
        for si in range(len(terms[vi].slots)):
            if (vi, si) in assign:
                Pin = [a + b for a, b in zip(Pin, ecoef(assign[(vi, si)]))]
        ell.append((1, list(Pin)))
    mom = {}
    for (vi, si), ei in assign.items():
        mom[(vi, si)] = (0, ecoef(ei))
    mom[(0, legs[0][0])] = (-1, [0] * E.NE)
    mom[(0, legs[0][1])] = ell[L]
    for vi in range(1, L + 1):
        mom[(vi, legs[vi][0])] = ell[vi - 1]
        mom[(vi, legs[vi][1])] = (-ell[vi][0], [-c for c in ell[vi][1]])
    pos, par = {}, []
    for vi, t in enumerate(terms):
        for si, s in enumerate(t.slots):
            pos[(vi, si)] = len(par)
            par.append(PARITY[s.f])
    order, line_pairs = [], []
    for a, b in lines:
        if pos[a] > pos[b]:
            a, b = b, a
        line_pairs.append((a, b))
        order += [pos[a], pos[b]]
    ext_order = sorted(assign, key=lambda x: assign[x])
    order += [pos[x] for x in ext_order]
    ferm = [p for p in order if par[p]]
    inv = sum(1 for i in range(len(ferm)) for j in range(i + 1, len(ferm)) if ferm[i] > ferm[j])
    coef = -1 if inv % 2 else 1
    # --- Feynman lines: line li carries mom[a]
    E.set_lines([mom[a] for a, b in line_pairs if self.den_line(terms[a[0]].slots[a[1]])])
    n = E.nl
    X = terms[0]
    genE = getattr(X, "genE", False)
    letters = getattr(X, "letter", [None] * len(X.slots))
    weights = getattr(X, "weight", ["1"] * len(X.slots))
    # signature: per insertion slot (letter, weight, sk, P coefficients); Q(x) = P - sk K(x) rebuilt later
    lines_sig = tuple((sk, tuple(cs)) for sk, cs in E.lines)
    slot_sig = tuple((letters[si], weights[si], mom[(0, si)][0], tuple(mom[(0, si)][1])) for si in range(len(X.slots)))
    sig = (n, lines_sig, slot_sig)
    # labels
    lab = {}
    counter = itertools.count()

    def glab(vi, local):
        key = (vi, local)
        if key not in lab:
            lab[key] = f"g{next(counter)}"
        return lab[key]

    knodes, node_label = [], {}
    for vi, t in enumerate(terms):
        for (si, local) in t.hat_mom:
            sk = mom[(vi, si)][0]
            if sk == 0:
                return
            coef *= sk
            nid = ("Kh", vi, si, local)
            knodes.append(nid)
            node_label[nid] = glab(vi, local)
    merges = []
    for a, b in line_pairs:
        sa, sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
        if sa.f == "V" and sa.hat:
            merges.append((glab(a[0], sa.label), glab(b[0], sb.label)))

    def term_pt(vi):
        t = terms[vi]
        axes = [f"a{vi}_{si}" for si, s in enumerate(t.slots) if s.axis()]
        maxes = [f"m{vi}_{j}" for j in range(len(t.mom_slots))]
        extra = ["genE"] if (vi == 0 and genE) else []
        P = PT(axes + maxes + extra, {(0, E.zero_k, E.zero_e): t.tensor})
        for j, si in enumerate(t.mom_slots):
            P = E.mul(P, E.momvec(mom[(vi, si)], "n" + maxes[j]), [(maxes[j], "n" + maxes[j])])
        return P

    def ax(slot):
        return f"a{slot[0]}_{slot[1]}"

    branches = [(term_pt(0), [])]
    for li, (a, b) in enumerate(line_pairs):
        sa, sb = terms[a[0]].slots[a[1]], terms[b[0]].slots[b[1]]
        pb = self.propagator(sa, sb, mom[a], "P" + ax(a), "P" + ax(b))
        newb = []
        for (Rb, words) in branches:
            for (G, word, _) in pb:
                if sa.axis():
                    con = [(x, "P" + x) for x in (ax(a), ax(b)) if x in Rb.axes]
                    R2 = E.mul(Rb, G, con)
                    R2.axes = [x[1:] if x.startswith("P") else x for x in R2.axes]
                else:
                    R2 = E.mul(Rb, G)
                newb.append((R2, words + [(li, word)]))
        branches = newb
        if li < L:
            vi = li + 1
            P = term_pt(vi)
            newb = []
            for (Rb, words) in branches:
                P2 = PT(["Q" + x for x in P.axes], P.t)
                con = [(x, "Q" + x) for x in P.axes if x in Rb.axes]
                R2 = E.mul(Rb, P2, con)
                R2.axes = [x[1:] if x.startswith("Q") else x for x in R2.axes]
                newb.append((R2, words))
            branches = newb
    ext_axes = [ax(x) for x in ext_order if terms[x[0]].slots[x[1]].axis()] + ["genE", "genL"]
    colour = self.colour(terms, line_pairs, assign, externals)
    if colour is None:
        return
    csign, ckey = colour
    lfac = self.lfactor(X, mom)
    if not genE:
        lfac = E.mul(lfac, PT(["genE"], {(0, E.zero_k, E.zero_e): np.eye(5, dtype=complex)[0]}))
    for (Rb, words) in branches:
        Rb = E.mul(Rb, lfac)
        assert sorted(Rb.axes) == sorted(ext_axes), (Rb.axes, ext_axes)
        Rb = E.transpose_to(Rb, ext_axes)
        H = self.hat(terms, line_pairs, words, assign, knodes, node_label, merges, glab)
        if not H:
            continue
        r, hv = H
        uv = E.uv(Rb, r)
        if not uv:
            continue
        d = results[(ckey, sig)]
        for npow, h in hv.items():
            for ee, arr in uv.items():
                dd = d.setdefault(ee, {})
                dd[npow] = dd.get(npow, 0) + arr * (0.5 * coef * csign * h)
