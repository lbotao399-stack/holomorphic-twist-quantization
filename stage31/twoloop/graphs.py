#!/usr/bin/env python3
"""Stage 31, two loops: amplitudes of every planar two-loop graph of topologies.py, manuscript action, exact
contraction of all fields on all lines (as stage24/q2_fan.py), any cut position, gauges G0 / GS / GH.

Conventions are those of q2_fan.py: a vertex is the interaction S restricted to its modes (one field per mode, both
colour orientations through the commutators, colour fixed by the embedding), the cut line is -Delta (the physical
BV Laplacian), every other line the propagator -(1/2)[d_G, Delta_phys]_+ (MC.physical_propagator); the external legs
at p1, p2 are pi-projected and restricted to the zero-form letter coordinates; operator tr(X0 X1 X2 Z), Z = bar_phi
spectator at p0; odd operators carry the odd source eta.  The weight of a graph in exp(hbar dP)(O exp(-S/hbar)) has
the extra sign (-1)^(number of interaction vertices) relative to these +S vertex factors; q2_fan's normalization
absorbs (-1)^3, so a graph with a quartic vertex (two interaction vertices) gets SIGN = -1 relative to q2_fan.

Quartic vertices (not in stage23/manuscript_cubic.py, which builds the cubic part):
    -(g^2/4) sum_{mu,nu} tr([V_mu,V_nu][V_mu,V_nu])      from -1/4 tr F^2, F = f0 + g[V,V]
    -g^2 sum_mu tr([V_mu, bar_phi][V_mu, phi])            from -tr(D bar_phi D phi), D = d + g[V, .]
(no antifield enters at quartic order).  Their normalization is checked against the classical master equation
in cme_quartic.py.

Momenta: numerical (Fractions) for scans, or ring variables (graphs_sym.py).
"""
from pathlib import Path
from fractions import Fraction as Fr
import itertools, json, sys, time
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
sys.path.insert(0, str(HERE))
import q1_pairs as QP
import q1_density_analyze as QDA
import topologies as TP
import ring
from ring import Poly
from superpoly import GQ
MK, MC, Exact = QP.MK, QP.MC, QP.Exact
NP, NF = MC.NP, MC.NF

neg4 = lambda m: tuple(-x for x in m)
add4 = lambda u, v: tuple(x + y for x, y in zip(u, v))


def route(G, prescribed, p1, p2):
    """line momenta (mode at the 'from' dart; lines from O are oriented away from O).  prescribed = {letter j or
    line index: 4-momentum} for two independent lines ('X0' etc. names the line of letter j).  Returns
    (lines [(label, from_dart, to_dart)], mom {label: 4-tuple of Fractions or sympy expressions})."""
    lines = []
    for i, (a, b) in enumerate(G["matching"]):
        if b[0] == "O":
            a, b = b, a
        lines.append((f"L{i}", a, b))
    verts = ["O"] + G["inter"]
    ext = {v: [] for v in verts}
    ext["O"].append(neg4(add4(p1, p2)))          # p0 = -(p1+p2)
    ext[G["ext"]["E"]].append(p1)
    ext[G["ext"]["E'"]].append(p2)
    pres = {}
    for key, m in prescribed.items():
        if isinstance(key, str):
            key = next(i for i, (_, a, _) in enumerate(lines) if a == ("O", key))
        pres[key] = m
    unknown = [i for i in range(len(lines)) if i not in pres]
    X = sp.symbols(f"x0:{len(unknown) * 4}")
    var = {i: X[4 * k:4 * k + 4] for k, i in enumerate(unknown)}
    val = lambda i, mu: var[i][mu] if i in var else sp.sympify(pres[i][mu])
    eqs = []
    for v in verts:
        for mu in range(4):
            e = sum(((a[0] == v) - (b[0] == v)) * val(i, mu) for i, (_, a, b) in enumerate(lines))
            e += sum(sp.sympify(x[mu]) for x in ext[v])
            eqs.append(e)
    sol = sp.solve(eqs, X, dict=True)
    assert len(sol) == 1 and all(x in sol[0] for x in X), "momenta not determined"
    sol = sol[0]
    tofr = lambda x: Fr(int(x.p), int(x.q)) if isinstance(x, sp.Rational) else sp.expand(x)
    mom = {}
    for i, (lab, a, b) in enumerate(lines):
        mom[lab] = tuple(tofr(sp.sympify(sol[var[i][mu]]) if i in var else sp.sympify(pres[i][mu])) for mu in range(4))
    return lines, mom, sorted(pres)


def to_sym(x):
    if isinstance(x, Fr):
        return sp.Rational(x.numerator, x.denominator)
    if isinstance(x, GQ):
        return sp.Rational(x.re.numerator, x.re.denominator) + sp.I * sp.Rational(x.im.numerator, x.im.denominator)
    if isinstance(x, Poly):
        return x.sym()
    return sp.expand(sp.sympify(x))


def to_ring(x):
    """momentum component for the CF arithmetic: Fraction, GQ (Gaussian rational) or ring Poly (symbolic)"""
    if isinstance(x, (Fr, GQ, Poly)):
        return x
    x = sp.expand(sp.sympify(x))
    if x.free_symbols:
        return ring.from_sym(x)
    re, im = x.as_real_imag()
    if im == 0:
        return Fr(int(re.p), int(re.q))
    return GQ(Fr(int(re.p), int(re.q)), Fr(int(im.p), int(im.q)))


class GraphModes(QP.PairModes):
    def __init__(self, G, emb, lines, mom, p1, p2):
        self.G, self.lines = G, lines
        moms = dict(mom)
        moms.update({"p1": tuple(p1), "p2": tuple(p2), "p0": neg4(add4(p1, p2))})
        col = {"p0": emb["colour"][("O", "Z")], "p1": emb["colour"][(G["ext"]["E"], "E")],
               "p2": emb["colour"][(G["ext"]["E'"], "E'")]}
        for lab, a, b in lines:
            col[lab] = emb["colour"][a]
            assert emb["colour"][b] == col[lab][::-1]
        positive = list(moms)
        self.modes = positive + ["-" + m for m in positive]
        self.idx = {m: i for i, m in enumerate(self.modes)}
        self.mom, self.momS, self.colour, self.negof = {}, {}, {}, {}
        for m in positive:
            for name, v, cl in ((m, moms[m], col[m]), ("-" + m, neg4(moms[m]), col[m][::-1])):
                self.mom[name] = tuple(to_ring(x) for x in v)
                self.momS[name] = tuple(to_sym(x) for x in v)
                self.colour[name] = cl
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * NP + f, self.idx[self.negof[m]] * NP + NF + f)
                 for m in self.modes for f in range(NF)]
        self.eta = len(self.modes) * NP
        self.S = MC.Space(MC.PARITY * len(self.modes) + [1], pairs)
        self.active = list(self.modes)
        # dart -> mode
        self.dart_mode = {}
        for lab, a, b in lines:
            self.dart_mode[a], self.dart_mode[b] = lab, "-" + lab
        self.dart_mode[(G["ext"]["E"], "E")] = "p1"
        self.dart_mode[(G["ext"]["E'"], "E'")] = "p2"

    def edge(self, lab):
        sel = {self.idx[lab], self.idx["-" + lab]}
        return MC.Space(self.S.par, [(f, x) for f, x in self.S.pairs if f // NP in sel])

    def vertex_modes(self, v):
        return [m for d, m in self.dart_mode.items() if d[0] == v]

    def quartic(self, quad):
        self.active = list(dict.fromkeys([*quad, *(self.negof[m] for m in quad)]))
        S, f = self.S, self.field
        tr = lambda x: MC.trace(S, x)
        comm = MC.comm
        g2 = MC.GAUGE * MC.GAUGE
        V = [f(mu) for mu in range(4)]
        phi, phib = f(12), f(16)
        out = {}
        for mu in range(4):
            for nu in range(4):
                if mu != nu:
                    out = S.add(out, tr((Exact.const(sp.Rational(-1, 4)) * g2) * (comm(V[mu], V[nu]) * comm(V[mu], V[nu]))))
            out = S.add(out, tr((-g2) * (comm(V[mu], phib) * comm(V[mu], phi))))
        self.active = list(self.modes)
        wanted = sorted(self.idx[m] for m in quad)
        return {mono: c for mono, c in out.items() if c and sorted(g // NP for g in mono) == wanted}


LET = ["c", "b", "g", "be"]


class Graph:
    """one planar diagram, numerical momenta"""

    def __init__(self, G, emb, prescribed, p1, p2, keys=("GS", "G0")):
        self.Gr = G
        lines, mom, self.free = route(G, prescribed, p1, p2)
        self.md = md = GraphModes(G, emb, lines, mom, p1, p2)
        self.keys = keys
        self.labels = [lab for lab, _, _ in lines]
        self.E = {lab: md.edge(lab) for lab in self.labels}
        self.DG = {key: {lab: md.S.derivation(md.lifted(QP.DATA, key, [lab, "-" + lab])[0], 1) for lab in self.labels}
                   for key in keys}
        proj = QP.projector(md)
        keep = set(QP.LETTER_REP.values())
        extm = {md.idx["p1"], md.idx["p2"]}
        self.V = {}
        for v in G["inter"]:
            modes = md.vertex_modes(v)
            Vv = md.vertex(modes) if G["val"][v] == 3 else md.quartic(modes)
            if any(m in ("p1", "p2") for m in modes):
                P = md.S.clean(proj(Vv))
                Vv = {mono: cf for mono, cf in P.items() if all(g % NP in keep for g in mono if g // NP in extm)}
            self.V[v] = Vv
        self.sign = (-1) ** ((3 - len(G["inter"])) % 2)        # relative to q2_fan's (-1)^3
        # order of contraction: after vertex j, contract lines with both ends present
        # vertex order: minimize the largest number of open lines (one end present) over the steps
        best = None
        for perm in itertools.permutations(G["inter"]):
            present, cost = {"O"}, []
            for v in perm:
                present.add(v)
                cost.append(sum((a[0] in present) != (b[0] in present) for _, a, b in lines))
            key_ = (max(cost), sum(cost))
            if best is None or key_ < best[0]:
                best = (key_, list(perm))
        self.order = best[1]
        self.after = {}
        present = {"O"}
        done = set()
        for v in self.order:
            present.add(v)
            ls = [lab for lab, a, b in lines if lab not in done and a[0] in present and b[0] in present]
            done |= set(ls)
            self.after[v] = ls

    def operator(self, word, Z="g", dots=("", "", "")):
        """tr(X0 X1 X2 Z); dots[j] = string of dotted indices of holomorphic derivatives D_{+a} on X_j
        (abelian part: multiplication by i k_{+a} of the letter's spoke momentum)"""
        md, S = self.md, self.md.S
        O = md.letter(Z, "p0", "")
        for j in reversed(range(len(word))):
            O = S.mul(md.letter(word[j], md.dart_mode[("O", f"X{j}")], dots[j]), O)
        odd = S.parity(O) == 1
        if odd:
            O = S.mul({(md.eta,): Exact.const(1)}, O)
        return O, odd

    def amplitude(self, O, cut, key):
        md, S = self.md, self.md.S
        F = O
        for v in self.order:
            F = S.mul(F, self.V[v])
            for lab in self.after[v]:
                if lab == cut:
                    F = S.scale(-1, self.E[lab].laplacian(1)(F))
                else:
                    F = MC.physical_propagator(md, self.E[lab], self.DG[key][lab], F)
                if not F:
                    return {}
        return S.clean(F)

    def cls(self, F):
        if not F:
            return {}
        return QDA.hol_class(QP.show(self.md, F))


def all_diagrams():
    out = []
    for G in TP.abstract_graphs():
        for emb in TP.embeddings(G):
            out.append((G, emb))
    return out


def name(G):
    s = TP.describe(G)
    return s


if __name__ == "__main__":
    import q2_fan as Q2F
    t0 = time.time()
    diags = all_diagrams()
    print(len(diags), "planar diagrams", flush=True)
    for G, emb in diags:
        print(name(G), emb["colour"])
