#!/usr/bin/env python3
"""Stage 24 (s_2): the n-loop fan graph of the MANUSCRIPT action, by exact contraction at numerical momenta.

Same action, free matrices, letters, external projection and conventions as q1_pairs.py / q1_density.py; the graph
and the bookkeeping follow stage17/fan_original.py.

Graph.  Operator  tr(X_0 X_1 ... X_n Z),  spectator Z = bar_phi at p0 (not contracted).
  spokes  k_j  (letter X_j at mode k_j, vertex v_j has the leg -k_j),     j = 0..n
  chain   r_j  (between v_{j-1} and v_j),                                 j = 1..n
  vertices  v_0 = (-k_0, p1, r_1),  v_j = (-k_j, -r_j, r_{j+1}),  v_n = (-k_n, -r_n, p2)
  momenta numerical: r_j = -p1 + k_0 + ... + k_{j-1},  p2 = r_n + k_n,  p0 = -(p1 + p2).
  Colour (planar, one face per loop): X_0 = (0,b_0), X_j = (b_{j-1}, b_j), X_n = (b_{n-1}, 2), Z = (2,0),
  outputs E = (0,1) at p1, E' = (1,2) at p2, r_j = (1, b_{j-1}); b_j = 3 + j all distinct.
Edges.  One edge carries the heat kernel (the physical BV Laplacian, -Delta_legacy), the others the propagator
  -(1/2)[d_G, Delta_phys]_+  (MC.physical_propagator), applied to the product after each vertex is multiplied in.
  At n = 1 this is checked to coincide term by term with MK.triangle (cross brackets) for all three positions.
Gauges.  GS = Pi G0 Pi + q^2 h (split), GH = Pi G0 Pi (only the cohomology components on the lines).
Numerators.  W_c = class of the amplitude on the zero-form letters at p1, p2 (pi projection, OUT_NORM).
  N_{k_m} = prod_{j != m} eps(k_j, r(j)),   N_{r_m} = eps(k_{m-1}, k_m) prod_{j != m-1, m} eps(k_j, r(j)),
  r(0) = -p1, r(j) = r_j,  eps(u, v) = u_1 v_2 - u_2 v_1 in the (+a) spinor components u_a = sum_mu SIG^mu_{0a} u_mu
  (the components of the holomorphic derivatives D_{+a}).
Usage:  python3 stage24/q2_fan.py n [word ...]      (word = letters joined by ',')
"""
from pathlib import Path
from fractions import Fraction as Fr
import itertools, json, sys, time
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
import q1_density_analyze as QDA
MK, MC, Exact = QP.MK, QP.MC, QP.Exact
NP = MC.NP
LET = ["c", "b", "g", "be"]
PAR = {"c": 1, "b": 0, "g": 0, "be": 1}

neg4 = lambda m: tuple(-x for x in m)
add4 = lambda u, v: tuple(x + y for x, y in zip(u, v))
CONFIGS = [
    [(Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7)),
     (Fr(-3, 4), Fr(2, 9), Fr(1, 6), Fr(-4, 7))],
    [(Fr(-1, 3), Fr(4, 7), Fr(2, 9), Fr(-3, 5)), (Fr(2, 5), Fr(-1, 6), Fr(1, 4), Fr(3, 8)), (Fr(-1, 2), Fr(2, 7), Fr(1, 9), Fr(-2, 3)),
     (Fr(4, 9), Fr(1, 5), Fr(-3, 8), Fr(2, 11))],
]


class FanModes(QP.PairModes):
    def __init__(self, n, spokes, p1):
        self.n = n
        a = [tuple(x) for x in spokes[:n + 1]]
        r, acc = [], neg4(p1)
        for j in range(n):
            acc = add4(acc, a[j])
            r.append(acc)
        p2 = add4(r[-1], a[n])
        p0 = neg4(add4(p1, p2))
        mom = {f"k{j}": a[j] for j in range(n + 1)}
        mom.update({f"r{j}": r[j - 1] for j in range(1, n + 1)})
        mom.update({"p1": tuple(p1), "p2": p2, "p0": p0})
        positive = list(mom)
        self.modes = positive + ["-" + m for m in positive]
        self.idx = {m: i for i, m in enumerate(self.modes)}
        bface = [3 + j for j in range(n)]
        col = {"p0": (2, 0), "p1": (0, 1), "p2": (1, 2)}
        for j in range(n + 1):
            col[f"k{j}"] = (0 if j == 0 else bface[j - 1], 2 if j == n else bface[j])
        for j in range(1, n + 1):
            col[f"r{j}"] = (1, bface[j - 1])
        self.mom, self.momS, self.colour, self.negof = {}, {}, {}, {}
        for m in positive:
            for name, v, cl in ((m, mom[m], col[m]), ("-" + m, neg4(mom[m]), col[m][::-1])):
                self.mom[name] = v
                self.momS[name] = tuple(sp.Rational(x.numerator, x.denominator) for x in v)
                self.colour[name] = cl
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * NP + f, self.idx[self.negof[m]] * NP + MC.NF + f)
                 for m in self.modes for f in range(MC.NF)]
        self.eta = len(self.modes) * NP
        self.S = MC.Space(MC.PARITY * len(self.modes) + [1], pairs)
        self.active = list(self.modes)
        self.edges = [f"k{j}" for j in range(n + 1)] + [f"r{j}" for j in range(1, n + 1)]

    def edge(self, lab):
        sel = {self.idx[lab], self.idx["-" + lab]}
        return MC.Space(self.S.par, [(f, x) for f, x in self.S.pairs if f // NP in sel])

    def triples(self):
        n = self.n
        out = []
        for j in range(n + 1):
            out.append([f"-k{j}", "p1" if j == 0 else f"-r{j}", f"r{j + 1}" if j < n else "p2"])
        return out


def plus(m):
    return [sum(MC.SIG[mu][0, a] * m[mu] for mu in range(4)) for a in range(2)]


def eps(u, v):
    U, V = plus([sp.Rational(x.numerator, x.denominator) for x in u]), plus([sp.Rational(x.numerator, x.denominator) for x in v])
    return sp.expand(U[0] * V[1] - U[1] * V[0])


def numerator(md, marked):
    n, kind, m = md.n, marked[0], int(marked[1:])
    r = lambda j: neg4(md.mom["p1"]) if j == 0 else md.mom[f"r{j}"]
    k = lambda j: md.mom[f"k{j}"]
    skip = {m} if kind == "k" else {m - 1, m}
    val = sp.Integer(1)
    for j in range(n + 1):
        if j not in skip:
            val *= eps(k(j), r(j))
    if kind == "r":
        val *= eps(k(m - 1), k(m))
    return sp.expand(val)


class Fan:
    def __init__(self, n, config, keys=("GS", "GH")):
        self.md = md = FanModes(n, config[:n + 1], config[n + 1])
        self.n, self.keys = n, keys
        self.E = {lab: md.edge(lab) for lab in md.edges}
        self.DG = {key: {lab: md.S.derivation(md.lifted(QP.DATA, key, [lab, "-" + lab])[0], 1) for lab in md.edges}
                   for key in keys}
        self.proj = QP.projector(md)
        self.V = [md.vertex(t) for t in md.triples()]
        # external legs: pi projection on the vertices that carry p1 (v_0) and p2 (v_n), keeping only the zero-form
        # letter coordinates (the class is read on those; no edge operation touches p1, p2)
        ext = {md.idx["p1"], md.idx["p2"]}
        keep = set(QP.LETTER_REP.values())
        for j in (0, n):
            P = md.S.clean(self.proj(self.V[j]))
            self.V[j] = {mono: cf for mono, cf in P.items()
                         if all(g % NP in keep for g in mono if g // NP in ext)}

    def operator(self, word, Z="g"):
        md, S = self.md, self.md.S
        O = md.letter(Z, "p0", "")
        for j in reversed(range(len(word))):
            O = S.mul(md.letter(word[j], f"k{j}", ""), O)
        odd = S.parity(O) == 1
        if odd:
            O = S.mul({(md.eta,): Exact.const(1)}, O)
        return O, odd

    def amplitude(self, O, marked, key):
        if not hasattr(self, '_evaluate'):
            from edge_product import evaluator
            self._evaluate = evaluator(self.md,self.V,self.E,lambda k,e:self.DG[k][e])
        return self._evaluate(O,marked,key)

    def amplitude_expanded(self, O, marked, key):
        md, S = self.md, self.md.S
        F = O
        for j in range(self.n + 1):
            F = S.mul(F, self.V[j])
            for lab in [f"k{j}"] + ([f"r{j}"] if j >= 1 else []):
                if lab == marked:
                    F = S.scale(-1, self.E[lab].laplacian(1)(F))
                else:
                    F = MC.physical_propagator(md, self.E[lab], self.DG[key][lab], F)
                if not F:
                    return {}
        return S.clean(F)

    def numerator_class(self, F):
        """raw (eta) coefficient of E(p1) E'(p2) Z(p0) on the zero-form letters, as {(E, E'): sympy number}"""
        if not F:
            return {}
        return QDA.hol_class(QP.show(self.md, F))


def run_word(n, word, configs=(0, 1), keys=("GS", "GH"), fans=None):
    out = {"word": " ".join(word), "per_config": []}
    for ci in configs:
        fan = fans[ci] if fans else Fan(n, CONFIGS[ci], keys)
        O, odd = fan.operator(word)
        out["odd_source_eta"] = odd
        rec = {}
        for marked in fan.md.edges:
            Nc = numerator(fan.md, marked)
            for key in keys:
                W = fan.numerator_class(fan.amplitude(O, marked, key))
                rec[(key, marked)] = {EE: sp.nsimplify(sp.expand(v / Nc)) for EE, v in W.items()}
        out["per_config"].append(rec)
    return out


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    words = [tuple(w.split(",")) for w in sys.argv[2:]] or list(itertools.product(LET, repeat=n + 1))
    t0 = time.time()
    fans = [Fan(n, CONFIGS[ci]) for ci in (0, 1)]
    print(f"setup [{time.time() - t0:.0f}s], vertex sizes {[len(v) for v in fans[0].V]}", flush=True)
    for word in words:
        r = run_word(n, word, fans=fans)
        for ci, rec in enumerate(r["per_config"]):
            for (key, marked), C in rec.items():
                print(ci, key, marked, {" ".join(k): str(v) for k, v in C.items()})
        print(f"[{time.time() - t0:.0f}s]", flush=True)
