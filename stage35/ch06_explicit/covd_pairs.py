#!/usr/bin/env python3
"""Stage 35 copy of stage24/covd_check.py with the letter pair as a parameter (env LX, LY; default g, b).
Stage 24: direct check that the outputs of Q_1 carry covariant derivatives D_{+a} = d_{+a} + g[V_{+a}, .].

Operator: the adjacent letters  phibar(k1) f(-k_last)  of a single-trace word (two-site density, as q1_density.py;
the spectator is left out, it is untouched).  Outputs: letters E at p1, E' at p2 (pi projection onto the zero-form
letters, p1 and p2 holomorphic), and one gauge field V_mu at p3 (raw, p3 general).  Split gauge GS.

All one-loop graphs of order g^3 with both letters on the loop and outputs (E, E', V):
  * boxes: three cubic vertices, externals in the boundary order of the V position;
  * triangles with one quartic vertex (-g^2/4 tr[V,V]^2, -g^2 tr[V,phibar][V,phi]) carrying two adjacent externals;
  * triangles of the quadratic part of the letter, f_quad = (ig/2)[V+1, V+2]: one V+ on the loop, the other V+ the
    external leg (V after E').
Each graph: heat kernel on one loop edge, propagator on the others, summed over the marked edge; loop momentum
symbolic, external momenta numerical; the local part from oneloop_int.py (exact; checked against stage 12).
Colour: planar, one inner face b; boundary 0 -> i1 -> i2 -> 2.

Prediction (covariant completion of the order-g^2 density D eps(b,c) E E' = -D eps^{ab} d_a E d_b E'):
  -D g eps^{ab}([V_a, E] d_b E' + d_a E [V_b, E'])  ->  in momentum space, with b = p1_+, c = p2_+,
    V left   (V E E'):  -i g D ( c_2 V_{+1} - c_1 V_{+2})
    V middle (E V E'):  -i g D (-(c_2 V_{+1} - c_1 V_{+2}) + (b_1 V_{+2} - b_2 V_{+1}))
    V right  (E E' V):  -i g D (-(b_1 V_{+2} - b_2 V_{+1}))
Calibration: the order-g^2 triangle in the same pipeline must give D eps(b,c) (q1_density.json).
Usage: python3 stage24/covd_check.py [config] [gauge GS|G0]   -> stage24/covd_check_<config>_<gauge>.json
"""
from pathlib import Path
import itertools, json, sys, time
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
import os
LX, LY = os.environ.get('LX', 'g'), os.environ.get('LY', 'b')
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
import q1_analyze as QA
import oneloop_int as OI
import ring
MK, MC, Exact = QP.MK, QP.MC, QP.Exact
NP = MC.NP
Poly = ring.Poly
g_, y_, yb_ = sp.symbols("g y ybar")
QSYM = tuple(ring.BASE[:4])
SPLUS = [[MC.SIG[mu][0, a] for mu in range(4)] for a in range(2)]          # V_{+a} = sum_mu SPLUS[a][mu] V_mu
SMINUS = [[MC.SIG[mu][1, a] for mu in range(4)] for a in range(2)]
B, I1, I2 = 3, 4, 5                                                         # inner face, boundary indices
KEY = "GS"


def holo(b1, b2):
    """4-vector with (+a) components (b1, b2) and (-a) components 0"""
    sol = QA.hol_sub(QA.B, QA.bp, QA.bm)
    return [sp.expand(sol[v].subs({QA.bp[0]: b1, QA.bp[1]: b2})) for v in QA.B]


def plus(p):
    return [sp.expand(sum(MC.SIG[mu][0, a] * p[mu] for mu in range(4))) for a in range(2)]


CONFIGS = {
    "A": (holo(sp.Rational(2, 3), sp.Rational(-5, 7)), holo(sp.Rational(3, 4), sp.Rational(1, 5)),
          [sp.Rational(1, 3), sp.Rational(-2, 7), sp.Rational(3, 5), sp.Rational(1, 4)]),
    "B": (holo(sp.Rational(-1, 2), sp.Rational(4, 9)), holo(sp.Rational(5, 6), sp.Rational(-2, 3)),
          [sp.Rational(-3, 8), sp.Rational(1, 6), sp.Rational(2, 5), sp.Rational(-5, 9)]),
}


class LoopModes(QP.PairModes):
    def __init__(self, loop, ext, colour):
        positive = list(loop) + list(ext)
        self.modes = positive + ["-" + m for m in positive]
        self.idx = {m: i for i, m in enumerate(self.modes)}
        self.mom, self.momS, self.colour, self.negof = {}, {}, {}, {}
        qP = tuple(Poly.var(i) for i in range(4))
        for m in positive:
            if m in loop:
                s = loop[m]
                mP = tuple(qP[i] - Poly.const(s[i]) for i in range(4))
                mS = tuple(QSYM[i] - s[i] for i in range(4))
            else:
                p = ext[m]
                mP = tuple(Poly.const(p[i]) for i in range(4))
                mS = tuple(sp.sympify(p[i]) for i in range(4))
            self.mom[m], self.mom["-" + m] = mP, tuple(-x for x in mP)
            self.momS[m], self.momS["-" + m] = mS, tuple(-x for x in mS)
            self.colour[m], self.colour["-" + m] = colour[m], colour[m][::-1]
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * NP + f, self.idx[self.negof[m]] * NP + MC.NF + f) for m in self.modes for f in range(MC.NF)]
        self.eta = len(self.modes) * NP
        self.S = MC.Space(MC.PARITY * len(self.modes) + [1], pairs)
        self.active = list(self.modes)

    def edge(self, lab):
        sel = {self.idx[lab], self.idx["-" + lab]}
        return MC.Space(self.S.par, [(f, x) for f, x in self.S.pairs if f // NP in sel])

    def quartic(self, modes):
        self.active = list(modes) + [self.negof[m] for m in modes]
        S, f = self.S, self.field
        V = [f(mu) for mu in range(4)]
        phi, phib = f(12), f(16)
        g2 = MC.GAUGE * MC.GAUGE
        out = {}
        for mu in range(4):
            for nu in range(4):
                out = S.add(out, MC.trace(S, (Exact.const(sp.Rational(-1, 4)) * g2) * (MC.comm(V[mu], V[nu]) * MC.comm(V[mu], V[nu]))))
            out = S.add(out, MC.trace(S, (Exact.const(-1) * g2) * (MC.comm(V[mu], phib) * MC.comm(V[mu], phi))))
        self.active = list(self.modes)
        want = sorted(self.idx[m] for m in modes)
        return {mono: c for mono, c in out.items() if sorted(gg // NP for gg in mono) == want}


def exact_terms(cf):
    """Exact -> {q exponent alpha: sympy coefficient}"""
    out = {}
    for part, fac in ((cf.a, sp.Integer(1)), (cf.b, sp.sqrt(2))):
        for e, c in part.t.items():
            assert all(x == 0 for x in e[4:12]), e
            val = (sp.Rational(c.re.numerator, c.re.denominator) + sp.I * sp.Rational(c.im.numerator, c.im.denominator)) * fac
            val *= g_ ** e[12] * y_ ** e[13] * yb_ ** e[14]
            out[tuple(e[:4])] = out.get(tuple(e[:4]), 0) + val
    return out


class Graph:
    """a polygon: operator legs X (k1) and Y (-k_{n+1}), vertices v_1..v_n with externals; loop edges k1..k_{n+1}"""

    def __init__(self, groups, ext_mom, kinds, opY, extra_ext=None, p3="V"):
        """groups: list of tuples of external names per vertex (boundary order); kinds: 'c' cubic or 'q' quartic;
        opY: 'f' (letter f at -k_{n+1}) or 'fquad' (one V+ of f_quad at -k_{n+1}, the other at extra_ext)"""
        n = len(groups)
        self.n = n
        loop, shift = {}, [0, 0, 0, 0]
        loop["k1"] = [0, 0, 0, 0]
        for j, grp in enumerate(groups):
            for e in grp:
                shift = [sp.expand(a + b) for a, b in zip(shift, ext_mom[e])]
            loop[f"k{j + 2}"] = list(shift)
        self.shifts = [loop[f"k{j + 1}"] for j in range(n + 1)]
        bnd = [e for grp in groups for e in grp] + ([extra_ext] if extra_ext else [])
        idxs = [0, I1, I2, 2][:len(bnd) + 1] if len(bnd) == 3 else [0, 1, 2]
        if len(bnd) == 3:
            idxs = [0, I1, I2, 2]
        colour = {}
        for t, e in enumerate(bnd):
            colour[e] = (idxs[t], idxs[t + 1])
        colour["k1"] = (0, B)
        pos = 0
        for j, grp in enumerate(groups):
            pos += len(grp)
            colour[f"k{j + 2}"] = (idxs[pos], B)
        exts = {e: ext_mom[e] for e in bnd}
        self.md = md = LoopModes(loop, exts, colour)
        S = md.S
        self.edges = [f"k{j + 1}" for j in range(n + 1)]
        self.E = {e: md.edge(e) for e in self.edges}
        self.DG = {e: S.derivation(md.lifted(QP.DATA, KEY, [e, "-" + e])[0], 1) for e in self.edges}
        proj = QP.projector(md)
        proj3 = projector_p3(md) if (p3 == "letters" and "p3" in md.idx) else None
        keep_letters = set(QP.LETTER_REP.values())
        self.p3 = p3
        ext_idx = {md.idx[e]: e for e in bnd}
        self.V = []
        for j, grp in enumerate(groups):
            triple = [f"-k{j + 1}", f"k{j + 2}"] + list(grp)
            Vt = md.vertex(triple) if kinds[j] == "c" else md.quartic(triple)
            if any(e in ("p1", "p2") for e in grp):
                Vt = S.clean(proj(Vt))
            if proj3 is not None and "p3" in grp:
                Vt = S.clean(proj3(Vt))
            ok3 = (lambda f: f < 4) if p3 == "V" else (lambda f: f in keep_letters)
            Vt = {mono: cf for mono, cf in Vt.items()
                  if all((ext_idx[gg // NP] == "p3" and ok3(gg % NP)) or (ext_idx[gg // NP] != "p3" and gg % NP in keep_letters)
                         for gg in mono if gg // NP in ext_idx)}
            self.V.append(Vt)
        # operator
        last = f"-k{n + 1}"
        X = md.letter(LX, "k1", "")
        if opY == "f":
            Y = md.letter(LY, last, "")
        else:
            sV = lambda a, mode: {(md.idx[mode] * NP + mu,): Exact.const(SPLUS[a][mu]) for mu in range(4) if SPLUS[a][mu] != 0}
            Y = S.add(S.mul(sV(0, last), sV(1, extra_ext)), S.scale(-1, S.mul(sV(1, last), sV(0, extra_ext))))
            Y = S.scale(Exact.const(sp.I / 2) * MC.GAUGE, Y)
        self.O = S.mul(X, Y)
        if S.parity(self.O) == 1:
            self.O = S.mul({(md.eta,): Exact.const(1)}, self.O)

    def numerator(self, marked):
        md, S = self.md, self.md.S
        F = self.O
        for j in range(self.n):
            F = S.mul(F, self.V[j])
            labs = [f"k{j + 1}"] + ([f"k{self.n + 1}"] if j == self.n - 1 else [])
            for lab in labs:
                if lab == marked:
                    F = S.scale(-1, self.E[lab].laplacian(1)(F))
                else:
                    F = MC.physical_propagator(md, self.E[lab], self.DG[lab], F)
            if not F:
                return {}
        return S.clean(F)

    def integrate(self, cache):
        """sum over the marked edge of the local part; returns ({output monomial: value}, {monomial: 1/eps part})"""
        tot, div = {}, {}
        key = tuple(tuple(s) for s in self.shifts)
        for c, marked in enumerate(self.edges, start=1):
            F = self.numerator(marked)
            for mono, cf in F.items():
                for alpha, val in exact_terms(cf).items():
                    ck = (key, alpha)
                    if ck not in cache:
                        cache[ck] = (OI.local_parts(alpha, self.shifts), OI.local_parts(alpha, self.shifts, divergent=True))
                    lp, dp = cache[ck]
                    tot[mono] = tot.get(mono, 0) + val * lp[c]
                    div[mono] = div.get(mono, 0) + val * dp[c]
        return tot, div

    def read(self, values):
        """{(E, E', mu or None): value} with OUT_NORM; mu = index of V_mu at p3"""
        md = self.md
        out = {}
        for mono, v in values.items():
            v = sp.expand(v)
            if v == 0:
                continue
            k = {}
            for gg in mono:
                if gg == md.eta:
                    continue
                k[md.modes[gg // NP]] = gg % NP
            E = QA.FIELD_LETTER[MC.NAMES[k["p1"]]]
            Ep = QA.FIELD_LETTER[MC.NAMES[k["p2"]]]
            mu = k.get("p3")
            val = v * QA.OUT_NORM[E] * QA.OUT_NORM[Ep]
            if self.p3 == "letters" and mu is not None:
                mu = QA.FIELD_LETTER[MC.NAMES[mu]]
                val *= QA.OUT_NORM[mu]
            out[(E, Ep, mu)] = sp.expand(out.get((E, Ep, mu), 0) + val)
        return out


def projector_p3(md):
    """pi on the leg p3 (as QP.projector does for p1, p2)"""
    S = md.S
    image = {gg: {gg: Exact.const(1)} for gg in range(S.n)}
    base = md.idx["p3"] * NP
    sub = dict(zip(MC.free.Q, md.momS["p3"]))
    for kind, indices in MC.BLOCKS:
        pi = QP.DATA[kind]["pi"].subs(sub, simultaneous=True)
        for j, gj in enumerate(indices):
            img = {}
            for col in range(8):
                if pi[col, j] != 0:
                    img[base + QP.REP[(kind, col)]] = Exact.const(sp.expand(pi[col, j]))
            image[base + gj] = img
    return S.automorphism(image)


def control_letters(cfg, key):
    """positive control: the same order-g^3 graphs with a zero-form letter (instead of V) at p3"""
    global KEY
    KEY = key
    p1, p2, p3 = CONFIGS[cfg]
    mom = {"p1": p1, "p2": p2, "p3": p3}
    cache, out = {}, {}
    for posn, groups in (("left", [("p3",), ("p1",), ("p2",)]), ("middle", [("p1",), ("p3",), ("p2",)]), ("right", [("p1",), ("p2",), ("p3",)])):
        G = Graph(groups, mom, "ccc", "f", p3="letters")
        tot, div = G.integrate(cache)
        r = {k: v for k, v in G.read(tot).items() if v != 0}
        out[posn + " box"] = {" ".join(map(str, k)): str(v) for k, v in r.items()}
        print("control", posn, "box: outputs (E, E', letter at p3):", len(r), list(r.items())[:4], flush=True)
    return out


def vplus_parts(coeffs):
    """coefficients w_mu of V_mu -> (A_1, A_2, B_1, B_2) with sum_mu w_mu V_mu = sum_a A_a V_{+a} + B_a V_{-a}"""
    A = sp.symbols("A1 A2 B1 B2")
    eqs = [sp.Eq(sum(A[a] * SPLUS[a][mu] + A[2 + a] * SMINUS[a][mu] for a in range(2)), coeffs.get(mu, 0)) for mu in range(4)]
    sol = sp.solve(eqs, A, dict=True)[0]
    return [sp.expand(sol[x]) for x in A]


def main():
    global KEY
    cfg = sys.argv[1] if len(sys.argv) > 1 else "A"
    KEY = sys.argv[2] if len(sys.argv) > 2 else "GS"
    p1, p2, p3 = CONFIGS[cfg]
    mom = {"p1": p1, "p2": p2, "p3": p3}
    b, c = plus(p1), plus(p2)
    eps_bc = sp.expand(b[0] * c[1] - b[1] * c[0])
    dens = json.load(open(ROOT / "stage24" / "q1_density.json"))["pairs"][f"{LX} {LY}"][KEY]["D (order 0, coefficient of eps(b,c) E(p1) E'(p2), one face)"]
    D = {tuple(k.split()): sp.sympify(v, locals={"I": sp.I, "g": g_, "ybar": yb_}) for k, v in dens.items()}
    res = {"config": cfg, "p1": [str(x) for x in p1], "p2": [str(x) for x in p2], "p3": [str(x) for x in p3], "gauge": KEY}
    cache = {}
    t0 = time.time()
    # ---- calibration: order g^2 triangle
    G = Graph([("p1",), ("p2",)], mom, "cc", "f")
    tot, div = G.integrate(cache)
    cal = G.read(tot)
    want = {(E, Ep, None): sp.expand(v * eps_bc) for (E, Ep), v in D.items()}
    ok_cal = set(k for k, v in cal.items() if v != 0) == set(want) and all(sp.expand(cal[k] - want[k]) == 0 for k in want)
    res["calibration: order-g^2 triangle = D eps(b,c)"] = ok_cal
    res["calibration values"] = {" ".join(map(str, k)): str(v) for k, v in cal.items()}
    print("calibration", ok_cal, cal, f"[{time.time() - t0:.0f}s]", flush=True)
    # ---- order g^3 graphs with an external V at p3
    graphs = {
        "left": [("box", [("p3",), ("p1",), ("p2",)], "ccc", "f"),
                 ("quartic at v1", [("p3", "p1"), ("p2",)], "qc", "f"),
                 ("quartic at v2", [("p3",), ("p1", "p2")], "cq", "f")],
        "middle": [("box", [("p1",), ("p3",), ("p2",)], "ccc", "f"),
                   ("quartic at v1", [("p1", "p3"), ("p2",)], "qc", "f"),
                   ("quartic at v2", [("p1",), ("p3", "p2")], "cq", "f")],
        "right": [("box", [("p1",), ("p2",), ("p3",)], "ccc", "f"),
                  ("quartic at v1", [("p1", "p2"), ("p3",)], "qc", "f"),
                  ("quartic at v2", [("p1",), ("p2", "p3")], "cq", "f"),
                  ] + ([("f_quad triangle", [("p1",), ("p2",)], "cc", "fquad")] if LY == "b" else []),
    }
    pred_lin = {
        "left": lambda V: c[1] * V[0] - c[0] * V[1],
        "middle": lambda V: -(c[1] * V[0] - c[0] * V[1]) + (b[0] * V[1] - b[1] * V[0]),
        "right": lambda V: -(b[0] * V[1] - b[1] * V[0]),
    }
    res["positions"] = {}
    all_ok = ok_cal
    for posn, glist in graphs.items():
        total, per_graph = {}, {}
        for name, groups, kinds, opY in glist:
            G = Graph(groups, mom, kinds, opY, extra_ext="p3" if opY == "fquad" else None)
            tot, div = G.integrate(cache)
            r = G.read(tot)
            dv = {k: v for k, v in G.read(div).items() if v != 0}
            per_graph[name] = {"terms": {" ".join(map(str, k)): str(v) for k, v in r.items()},
                               "1/eps terms": {" ".join(map(str, k)): str(v) for k, v in dv.items()}}
            for k, v in r.items():
                total[k] = sp.expand(total.get(k, 0) + v)
            print(posn, name, len(r), "terms,", len(dv), "1/eps terms", f"[{time.time() - t0:.0f}s]", flush=True)
        # compare per output letter pair
        cmp = {}
        pairs = {(E, Ep) for (E, Ep, mu) in total} | set(D)
        ok_pos = True
        for EE in sorted(pairs):
            w = {mu: total.get((EE[0], EE[1], mu), 0) for mu in range(4)}
            A1, A2, B1, B2 = vplus_parts(w)
            Vsym = sp.symbols("Vp1 Vp2")
            pr = sp.expand(-sp.I * g_ * D.get(EE, 0) * pred_lin[posn](Vsym))
            pA = [sp.expand(pr.coeff(Vsym[0])), sp.expand(pr.coeff(Vsym[1]))]
            match = sp.expand(A1 - pA[0]) == 0 and sp.expand(A2 - pA[1]) == 0 and B1 == 0 and B2 == 0
            ok_pos &= match
            cmp[" ".join(EE)] = {"graphs: V+1, V+2, V-1, V-2": [str(x) for x in (A1, A2, B1, B2)],
                                 "covariant completion: V+1, V+2": [str(x) for x in pA], "equal": match}
            print("  ", posn, EE, "graphs", (A1, A2, B1, B2), "pred", pA, match, flush=True)
        res["positions"][posn] = {"graphs": per_graph, "comparison": cmp, "all equal": ok_pos}
        all_ok &= ok_pos
    res["ALL EQUAL (graphs = covariant completion)"] = all_ok
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(ROOT / "stage35" / "ch06_explicit" / "out" / f"covd_{LX}_{LY}_{cfg}_{KEY}.json", "w"), indent=1)
    print("ALL EQUAL:", all_ok)


if __name__ == "__main__":
    if len(sys.argv) > 3 and sys.argv[3] == "control":
        r = control_letters(sys.argv[1], sys.argv[2])
        json.dump(r, open(ROOT / "stage24" / f"covd_control_{sys.argv[1]}_{sys.argv[2]}.json", "w"), indent=1)
    else:
        main()
