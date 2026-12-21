#!/usr/bin/env python3
"""Stage 24: one-loop s_1 on every pair of letters, from the manuscript component action, in the standard and the
split gauge.

Generalizes stage23/manuscript_konishi.py (same action, same free matrices, same marked-triangle integrals):
  * every field on every internal line and every external leg (no restriction to the Konishi channel);
  * all cubic vertices: pure gauge, gauge-matter, and the superpotential vertices (W, Wbar kept as formal couplings);
  * operator tr(X Y) for any two letters of the free cohomology, with any holomorphic derivatives D_{+a};
  * two gauges: G0 (standard, Q^GF = q^2 H0^-1) and GS = Pi G0 Pi + q^2 h (split; [M,GS] = q^2, GS^2 = 0 checked).
Letters (columns of iota, which carry no momentum correction):
  c = c,  b = lambda_-^ddagger (+ iota corrections),  g = bar_phi,  be = psi_+ + i sqrt2 bar_F^ddagger  (3 x the iota column).
Output per marked edge: the integrated local part (rational, log(3/2), 1/eps), all external fields kept (raw s_1);
then the external projection pi onto the free cohomology (class).  Units and conventions as manuscript_konishi.

Usage:  python3 stage24/q1_pairs.py X Y [dX] [dY]     dX, dY = strings of dotted indices, e.g. '' '1' '12'
        letters X, Y in {c, b, g, be}.  Writes stage24/out/q1_<X><dX>_<Y><dY>.json
"""
from pathlib import Path
import itertools, json, sys, time

import sympy as sp

# SymPy bug guard: nsimplify of some exact rationals (e.g. 97/4320) returns a product of fractional powers, which the
# exact ring cannot read.  Exact Gaussian rationals are returned unchanged; everything else goes to nsimplify.
_nsimplify = sp.nsimplify


def _safe_nsimplify(c, *args, **kwargs):
    try:
        re_, im_ = sp.sympify(c).as_real_imag()
        if isinstance(re_, sp.Rational) and isinstance(im_, sp.Rational):
            return sp.sympify(c)
    except Exception:
        pass
    return _nsimplify(c, *args, **kwargs)


sp.nsimplify = _safe_nsimplify

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage23"))
import manuscript_konishi as MK          # noqa: E402  (sets the 16-slot ring and the manuscript action)
MC = MK.MC
from manuscript_exact import Exact       # noqa: E402

OUT = ROOT / "stage24" / "out"
OUT.mkdir(parents=True, exist_ok=True)

DATA = {kind: MC.free.data(kind) for kind, _ in MC.BLOCKS}
Q2 = sum(q * q for q in MC.free.Q)
for kind in DATA:
    d = DATA[kind]
    d["GS"] = (d["GH"] + Q2 * d["h"]).applyfunc(sp.expand)
    n = d["GS"].shape[0]
    assert all(sp.expand(x) == 0 for x in d["M"] * d["GS"] + d["GS"] * d["M"] - Q2 * sp.eye(n))
    assert all(sp.expand(x) == 0 for x in d["GS"] * d["GS"])

# letter -> (block, iota column, normalization)
LETTERS = {"c": ("vector", 7, 1), "b": ("vector", 6, 1), "g": ("chiral", 4, 1), "be": ("chiral", 7, 3)}
BLOCK = {kind: idx for kind, idx in MC.BLOCKS}


def rep_index(kind, col):
    """global field index representing an iota0 column (its first non-zero row)"""
    io = DATA[kind]["iota0"]
    i = next(i for i in range(io.shape[0]) if io[i, col] != 0)
    return BLOCK[kind][i]


REP = {(kind, col): rep_index(kind, col) for kind in DATA for col in range(8)}
LETTER_REP = {name: REP[(kind, col)] for name, (kind, col, _) in LETTERS.items()}


class PairModes(MK.TriangleModes):
    def field(self, index):
        return MC.CF([(Exact.const(1), (self.idx[m] * MC.NP + index,), self.colour[m], self.mom[m])
                      for m in self.active], MC.PARITY[index])

    def vertex(self, triple):
        self.active = list(triple) + [self.negof[m] for m in triple]
        V = MC.vertices(self, triple)
        self.active = list(self.modes)
        out = {}
        for key in ("pure_gauge", "gauge_matter", "W", "Wbar"):
            out = self.S.add(out, V[key])
        return out

    def letter(self, name, mode, dots):
        """polynomial terms {(coordinate,): coefficient} of the letter with derivatives D_{+a} (a in dots) at mode"""
        kind, col, norm = LETTERS[name]
        sub = dict(zip(MC.free.Q, self.momS[mode]))
        column = DATA[kind]["iota"][:, col].subs(sub, simultaneous=True)
        deriv = sp.Integer(1)
        for da in dots:
            deriv *= sum(sp.I * MC.SIG[mu][0, int(da) - 1] * self.momS[mode][mu] for mu in range(4))
        out = {}
        for i in range(column.shape[0]):
            if column[i] != 0:
                out[(self.idx[mode] * MC.NP + BLOCK[kind][i],)] = Exact.const(sp.expand(norm * column[i] * deriv))
        return out

    def operator_pair(self, X, dX, Y, dY):
        """tr(X Y) with both attachments: X on e1 (mode k1) and Y on e3 (mode -k3), and the reverse"""
        S = self.S
        out = {}
        for mX, mY in (("k1", "-k3"), ("-k3", "k1")):
            out = S.add(out, S.mul(self.letter(X, mX, dX), self.letter(Y, mY, dY)))
        return out


def run(X, Y, dX="", dY="", keys=("G0", "GS")):
    t0 = time.time()
    md = PairModes()
    S = md.S
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    DG = {key: {e: S.derivation(md.lifted(DATA, key, [f"k{e}", f"-k{e}"])[0], 1) for e in (1, 2, 3)} for key in keys}
    for key in keys:
        DG[key]['gauge'] = key
    O = md.operator_pair(X, dX, Y, dY)
    odd = S.parity(O) == 1
    if odd:
        O = S.mul({(md.eta,): Exact.const(1)}, O)
    total = {(key, m): {} for key in keys for m in (1, 2, 3)}
    for a, b, c, d in itertools.product(range(2), repeat=4):
        md.colour.update({"k1": (a, b), "-k1": (b, a), "k3": (a, b), "-k3": (b, a),
                          "k2": (c, d), "-k2": (d, c), "p1": (0, 1), "-p1": (1, 0), "p2": (1, 0), "-p2": (0, 1)})
        I1, I2 = md.vertex(["-k1", "k2", "p1"]), md.vertex(["-k2", "k3", "p2"])
        for key in keys:
            parts = MK.triangle(md, edges, DG[key], O, I1, I2)
            for m, poly in parts.items():
                total[key, m] = S.add(total[key, m], poly)
    table = MK.IntegralTable()
    result = {"pair": [X, dX, Y, dY], "odd_source_eta": odd, "seconds": None, "gauges": {}}
    proj = projector(md)
    for key in keys:
        rats, logs, pows = {}, {}, {}
        per_marked = {}
        for m in (1, 2, 3):
            rm, lm = {}, {}
            for mono, coef in total[key, m].items():
                r, l = table.integrate(coef, m)
                rm[mono] = rm.get(mono, Exact()) + r
                lm[mono] = lm.get(mono, Exact()) + l
                pows[mono] = pows.get(mono, Exact()) + table.integrate_divergence(coef, m)
            rm, lm = S.clean(rm), S.clean(lm)
            per_marked[m] = (rm, lm)
            for mono, v in rm.items():
                rats[mono] = rats.get(mono, Exact()) + v
            for mono, v in lm.items():
                logs[mono] = logs.get(mono, Exact()) + v
        rats, logs, pows = S.clean(rats), S.clean(logs), S.clean(pows)
        result["gauges"][key] = {
            "raw": {"rational": show(md, rats), "log(3/2)": show(md, logs), "1/eps": show(md, pows)},
            "raw_per_marked_edge": {m: {"rational": show(md, r), "log(3/2)": show(md, l)} for m, (r, l) in per_marked.items()},
            "class": {"rational": show(md, S.clean(proj(rats))), "log(3/2)": show(md, S.clean(proj(logs)))},
            "class_per_marked_edge": {m: {"rational": show(md, S.clean(proj(r))), "log(3/2)": show(md, S.clean(proj(l)))}
                                      for m, (r, l) in per_marked.items()},
        }
    result["seconds"] = round(time.time() - t0, 1)
    return result


def projector(md):
    """external legs at p1, p2 -> free cohomology (pi), each column represented by its leading field"""
    S = md.S
    image = {g: {g: Exact.const(1)} for g in range(S.n)}
    for mode in ("p1", "p2"):
        base = md.idx[mode] * MC.NP
        sub = dict(zip(MC.free.Q, md.momS[mode]))
        for kind, indices in MC.BLOCKS:
            pi = DATA[kind]["pi"].subs(sub, simultaneous=True)
            for j, gj in enumerate(indices):
                img = {}
                for col in range(8):
                    if pi[col, j] != 0:
                        img[base + REP[(kind, col)]] = Exact.const(sp.expand(pi[col, j]))
                image[base + gj] = img
    return S.automorphism(image)


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": str(c.sym() if hasattr(c, "sym") else c)} for m, c in poly.items() if c]


if __name__ == "__main__":
    X, Y = sys.argv[1], sys.argv[2]
    dX = sys.argv[3] if len(sys.argv) > 3 else ""
    dY = sys.argv[4] if len(sys.argv) > 4 else ""
    res = run(X, Y, dX, dY)
    name = f"q1_{X}{dX}_{Y}{dY}.json"
    json.dump(res, open(OUT / name, "w"), indent=1)
    print(name, "seconds", res["seconds"])
    for key, r in res["gauges"].items():
        print(key, "class:", json.dumps(r["class"])[:1500])
        print(key, "raw terms:", len(r["raw"]["rational"]), "log terms:", len(r["raw"]["log(3/2)"]), "1/eps:", len(r["raw"]["1/eps"]))
