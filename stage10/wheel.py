"""Stage 10: the one-loop supercharge Q_1 of the holomorphic theory on pairs of letters.

Holomorphic BF + adjoint beta-gamma + cubic potential in components (stage 9), gauge dbar^*.
For an operator  Y(-k3) R(p0) X(k1)  (X, Y zero-form letters, R a spectator) the one-loop term is
the sum over the position of the marked edge of the three-vertex wheels

    W_c = Delta^(c) d_P^(a) d_P^(b) ( O I_1 I_2 ),        (a,b,c) cyclic,

where the marked edge carries the heat kernel and the other two the propagator.
Each numerator is  n_c(X,Y) * eps(v(k_a), v(k_b)) * (external monomial).

Letter model: zero-form letters with the odd pairing Pi (c<->b, gamma<->beta) and the cubic
function W with Q_0 = {W, .}_Pi.  T(X,Y) is the triangle contraction of O, W, W with Pi.
Result checked here:  W_c = n * eps(v(k_a), v(k_b)) * T  with one constant n for all pairs.
"""
import sys, os, json, itertools
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(OUT, "..", "stage9"))
from hol import *
import sympy as sp

GN = ["G1", "G2a", "G2b", "G3", "G4a", "G4b"]
MN = ["M1", "M2", "M3", "M4", "M5", "M6"]
NF_ = 2
LAM = Fr(1)                      # coefficient of the potential W1 - W2 of flavour 0
neg = lambda m: tuple(-x for x in m)
add4 = lambda a, b: tuple(x + y for x, y in zip(a, b))
sub4 = lambda a, b: tuple(x - y for x, y in zip(a, b))
sym = lambda z: sp.Rational(z.re.numerator, z.re.denominator) + sp.I * sp.Rational(z.im.numerator, z.im.denominator)


def vv(m, j):
    return GQ(m[2 * j], -m[2 * j + 1])


def eps_v(ka, kb):
    return vv(ka, 0) * vv(kb, 1) - vv(ka, 1) * vv(kb, 0)


class Setup:
    def __init__(self, k1, p1, p2, T, sides="LR"):
        k2 = sub4(k1, p1); k3 = sub4(k2, p2); p0 = neg(add4(p1, p2))
        self.k, self.p = {1: k1, 2: k2, 3: k3}, {0: p0, 1: p1, 2: p2}
        col = {k1: (1, 0), k2: (2, 0), k3: (3, 0), p1: (1, 2), p2: (2, 3), p0: (3, 1)}
        col.update({neg(m): (j, i) for m, (i, j) in list(col.items())})
        h = self.h = Hol(col, NF_)
        S, md, N = h.S, h.md, h.NFH
        self.N = N
        Gc = h.gauge_cubic()
        S3 = h.lin([T.xg[n] for n in GN], [Gc[n] for n in GN])
        for side in sides:
            for i in range(NF_):
                Mc = h.matter_cubic(i, i, side)
                S3 = h.add(S3, h.lin([T.norm[side] * T.xm[side][n] for n in MN], [Mc[n] for n in MN]))
        self.S2 = h.kinetic()
        self.I = h.add(S3, S.scale(gq(LAM), h.add(h.W1(0, 0, 0), S.scale(gq(-1), h.W2(0, 0, 0)))))
        self.cls = {}
        for e, m in self.k.items():
            self.cls[md.idx[m]] = self.cls[md.idx[neg(m)]] = f"e{e}"
        for e, m in self.p.items():
            self.cls[md.idx[m]] = self.cls[md.idx[neg(m)]] = f"x{e}"
        n = md.n
        self.mode_of = lambda g: md.modes[g // n]
        # free differential on generators
        self.Qcols = {}
        for g in range(S.n):
            img = bracket(S, self.S2, {(g,): gq(1)})
            self.Qcols[g] = {mono[0]: cf for mono, cf in img.items()}
        self.Q = S.derivation(self.Qcols, 1)
        self.G = self.solve_G()

    def restrict(self, classes):
        want = sorted(classes)
        return {m: cf for m, cf in self.I.items() if sorted(self.cls[g // self.h.md.n] for g in m) == want}

    def solve_G(self):
        """dbar^* on coordinates: the unique operator of the form below with [Q, G] = q^2"""
        h, md, N = self.h, self.h.md, self.N
        xs = sp.symbols("x1:4 y1:5 X1:4 Y1:5")
        gx, gy, mx, my = xs[0:3], xs[3:7], xs[7:10], xs[10:14]

        def cols(m, sub=None):
            v1, v2 = sym(vv(m, 0)), sym(vv(m, 1))
            base = md.idx[m] * md.n
            out = {}
            blocks = [(0, gx, gy)] + [(4 + 4 * i, mx, my) for i in range(NF_)]
            for off, x, y in blocks:
                f0, f1, f2, f3 = (base + off + j for j in range(4))
                a0, a1, a2, a3 = (base + N + off + j for j in range(4))        # partners of f0..f3
                out[f0] = {f1: x[0] * v1, f2: x[0] * v2}
                out[f1] = {f3: x[1] * v2}
                out[f2] = {f3: x[2] * v1}
                out[a3] = {a1: y[0] * v2, a2: y[1] * v1}
                out[a1] = {a0: y[2] * v1}
                out[a2] = {a0: y[3] * v2}
            if sub:
                out = {g: {j: gq(sp.nsimplify(sp.expand(c.subs(sub)))) for j, c in col.items()} for g, col in out.items()}
            return out
        eqs = []
        for m0 in (self.k[1], self.k[2], self.p[1]):          # several momenta: the coefficients are constants
            Gs = cols(m0)
            q2 = sum(x * x for x in m0)
            base = md.idx[m0] * md.n
            for g in range(base, base + md.n):
                acc = {}
                for j, c in Gs.get(g, {}).items():                 # Q(G g)
                    for l, c2 in self.Qcols.get(j, {}).items():
                        acc[l] = acc.get(l, 0) + c * sym(c2)
                for j, c in self.Qcols.get(g, {}).items():         # G(Q g)
                    for l, c2 in Gs.get(j, {}).items():
                        acc[l] = acc.get(l, 0) + sym(c) * c2
                acc[g] = acc.get(g, 0) - sp.Rational(q2.numerator, q2.denominator)
                eqs += [sp.expand(e) for e in acc.values()]
        sol = sp.solve([e for e in eqs if e != 0], xs, dict=True)
        assert len(sol) == 1 and len(sol[0]) == len(xs), sol
        self.Gsol = {str(k_): str(v) for k_, v in sol[0].items()}
        G = {}
        for m in md.modes:
            G.update(cols(m, sol[0]))
        direct = dolbeault_adjoint(self.Qcols)
        assert G == direct
        return direct

    def edge_ops(self, e, pairs=None):
        """(marked-edge contraction, propagator contraction) on the edge e"""
        h, S = self.h, self.h.S
        modes = {self.h.md.idx[self.k[e]], self.h.md.idx[neg(self.k[e])]}
        n = h.md.n
        pe = [(f, a) for f, a in (pairs or S.pairs) if f // n in modes]
        Se = Space(S.par, pe)
        D0 = Se.laplacian(1)
        DG = S.derivation({g: col for g, col in self.G.items() if g // n in modes}, 1)
        dP = lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))
        return D0, dP


LETTERS = {"c": 0, "g": 4, "b": "N+3", "be": "N+7"}      # zero-form letters: c, gamma^{0,0}, B^{2,0}, beta^{2,0}
SPECT = 8                                               # gamma^{0,0} of flavour 1 as spectator


def run(k1, p1, p2, T, log, tag):
    su = Setup(k1, p1, p2, T)
    h, S, md, N = su.h, su.h.S, su.h.md, su.N
    idx = lambda L: (N + int(L[2:]) if isinstance(L, str) else L)
    gen = lambda L, m: md.gen(idx(LETTERS[L]) if L in LETTERS else L, m)
    k, p = su.k, su.p
    # sanity: [Q, d_P] = q^2 Delta on each edge, on all monomials of degree two in the edge variables
    ok = True
    for e in (1, 2, 3):
        D0, dP = su.edge_ops(e)
        q2 = sum(x * x for x in k[e])
        gens_e = [g for g in range(S.n) if su.cls[g // md.n] == f"e{e}"]
        for g1 in gens_e:
            for g2 in gens_e:
                r = S.mmul((g1,), (g2,))
                if r is None:
                    continue
                mono = {r[1]: gq(r[0])}
                lhs = S.sub(su.Q(dP(mono)), dP(su.Q(mono)))
                ok = ok and not S.sub(lhs, S.scale(q2, D0(mono)))
    log[f"{tag}: [Q, d_P] = q^2 Delta on the three edges"] = ok
    log[f"{tag}: dbar^* coefficients"] = su.Gsol
    I1, I2 = su.restrict(["e1", "e2", "x1"]), su.restrict(["e2", "e3", "x2"])

    # ---- letter model: Pi and W from Q_0 on the zero-form letters
    cf_, gf, bf, bef = h.c, h.g0[0], h.B20, h.b20[0]
    Wstruct = {"bcc": h.tr(bf * (cf_ * cf_)), "be c g": h.tr(bef * (cf_ * gf)), "be g c": h.tr(bef * (gf * cf_)),
               "ggg": h.tr(gf * (gf * gf))}
    partner = {0: N + 3, 4: N + 7, N + 3: 0, N + 7: 4}          # letter <-> letter under Pi
    top = {0: N + 0, 4: N + 4, N + 3: 3, N + 7: 7}              # letter -> its BV partner (top component)
    zero_forms = {0, 4, N + 3, N + 7}
    n = md.n
    Q0 = {}
    for L in zero_forms:                                       # Q_0 of the letter at p0: zero-form part of {I, letter}
        g = md.gen(L, p[0])
        img = bracket(S, su.I, {(g,): gq(1)})
        Q0[L] = {m: cf for m, cf in img.items() if all((x % n) in zero_forms for x in m)}
    best = None
    for sg, sm in itertools.product((1, -1), repeat=2):
        pairs = []
        for m in md.modes:
            a, b_ = md.gen(0, m), md.gen(N + 3, neg(m))
            pairs.append((a, b_) if sg == 1 else (b_, a))
            a, b_ = md.gen(4, m), md.gen(N + 7, neg(m))
            pairs.append((a, b_) if sm == 1 else (b_, a))
        SP = Space(S.par, pairs)
        names = list(Wstruct)
        vecs = []
        for nm in names:
            v = {}
            for L in zero_forms:
                g = md.gen(L, p[0])
                img = bracket(SP, Wstruct[nm], {(g,): gq(1)})
                v.update({(L, m): cf for m, cf in img.items()})
            vecs.append(v)
        target = {(L, m): cf for L in zero_forms for m, cf in Q0[L].items()}
        rk, ker = echelon(vecs + [target])
        sols = [x for x in ker if x.get(len(names))]
        if sols:
            x = sols[0]
            coef = {nm: gq(0) - x.get(i, gq(0)) / x[len(names)] for i, nm in enumerate(names)}
            best = (sg, sm, coef, pairs)
            break
    assert best, "Q_0 on letters is not Hamiltonian for Pi"
    sg, sm, coef, pairsPi = best
    log[f"{tag}: letter model"] = {"orientation of Pi (gauge, matter)": [sg, sm], "W": {k_: repr(v) for k_, v in coef.items()}}
    Wlet = h.add(*[S.scale(coef[nm], Wstruct[nm]) for nm in Wstruct])
    su_let = {m: cf for m, cf in Wlet.items()}
    restrictW = lambda classes: {m: cf for m, cf in su_let.items() if sorted(su.cls[g // n] for g in m) == sorted(classes)}
    W1_, W2_ = restrictW(["e1", "e2", "x1"]), restrictW(["e2", "e3", "x2"])
    SPi = Space(S.par, pairsPi)

    def lap_edge(e):
        modes = {md.idx[k[e]], md.idx[neg(k[e])]}
        return Space(S.par, [(f, a) for f, a in pairsPi if f // n in modes]).laplacian(1)

    names = {0: "c", 4: "g", N + 3: "b", N + 7: "be", SPECT: "R"}
    res = {}
    for X, Y in itertools.product(LETTERS, repeat=2):
        gY, gR, gX = gen(Y, neg(k[3])), md.gen(SPECT, p[0]), gen(X, k[1])
        r1 = S.mmul((gY,), (gR,)); r2 = S.mmul(r1[1], (gX,))
        if r2 is None:
            continue
        O = {r2[1]: gq(r1[0] * r2[0])}
        prod = S.mul(S.mul(O, I1), I2)
        ext_only = lambda pol: {m: cf for m, cf in pol.items() if all(su.cls[g // n][0] == "x" for g in m)}
        ops = {e: su.edge_ops(e) for e in (1, 2, 3)}
        out = {}
        for c_, (a_, b_) in {1: (2, 3), 2: (3, 1), 3: (1, 2)}.items():
            Wc = ext_only(ops[c_][0](ops[a_][1](ops[b_][1](prod))))
            ev = eps_v(k[a_], k[b_])
            out[c_] = {m: cf / ev for m, cf in Wc.items()}
        Tl = ext_only(lap_edge(1)(lap_edge(2)(lap_edge(3)(S.mul(S.mul(O, W1_), W2_)))))
        monos = sorted(set().union(*[set(o) for o in out.values()], set(Tl)))
        entry = []
        for m in monos:
            word = [(names.get(g % n, f"#{g % n}"), su.cls[g // n]) for g in m]
            entry.append({"monomial": " ".join(f"{a}({b})" for a, b in word),
                          "n1,n2,n3": [repr(out[c_].get(m, gq(0))) for c_ in (1, 2, 3)],
                          "letter-model triangle T": repr(Tl.get(m, gq(0)))})
        res[f"{X},{Y}"] = entry
    log[f"{tag}: wheels"] = res
    return res


if __name__ == "__main__":
    T = Theory(1, "adjoint")
    log = {}
    cfgs = [((Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))),
            ((Fr(-1, 3), Fr(4, 7), Fr(2, 9), Fr(-3, 5)), (Fr(2, 5), Fr(-1, 6), Fr(1, 4), Fr(3, 8)), (Fr(-1, 2), Fr(2, 7), Fr(1, 9), Fr(-2, 3)))]
    for i, (k1, p1, p2) in enumerate(cfgs):
        res = run(k1, p1, p2, T, log, f"configuration {i}")
        if i == 0:
            for key, entry in res.items():
                for e in entry:
                    print(f"({key:6s}) -> {e['monomial']:28s} n = {e['n1,n2,n3']}   T = {e['letter-model triangle T']}")
    same = log["configuration 0: wheels"] == log["configuration 1: wheels"]
    log["the coefficients do not depend on the momenta"] = same
    print("momentum independent:", same)
    for k_, v in log.items():
        if "wheels" not in k_:
            print(k_, ":", v)
    json.dump(log, open(os.path.join(OUT, "wheel.json"), "w"), indent=1, default=str)
