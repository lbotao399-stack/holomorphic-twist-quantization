"""Stage 16: the n-loop fan graph of the holomorphic theory by exact Wick contraction in components.

Holomorphic BF + adjoint beta-gamma + cubic potential in components (engine of stage 9), gauge dbar^*.
Operator        O = R(p0) X_0(a_0) X_1(a_1) ... X_n(a_n)      (X_j zero-form letters, R a spectator)
Vertices        v_0, ..., v_n   (cubic vertices of the interaction)
Edges           e_j : X_j -- v_j   (momentum a_j),     r_j : v_{j-1} -- v_j   (momentum c_j),
External legs   p1 at v_0, p2 at v_n.
For each position c of the heat-kernel edge:
        W_c = Delta^(c)  prod_{e != c} d_P^(e)  ( O I_{v_0} ... I_{v_n} ),
with d_P the contraction with dbar^* K_0 and Delta the contraction with K_0 (as in stage 10).

Claim checked:   W_c = C * N_c   with one coefficient C per output monomial, the same for every c, where
   N_{e_m} = prod_{j != m} eps(a_j, r_j),      N_{r_m} = eps(a_{m-1}, a_m) prod_{j != m-1, m} eps(a_j, r_j),
   r_0 = -p1,  r_j = c_j = a_0 + ... + a_{j-1} - p1,
eps(k,k') = eps^{ij} k_i k'_j on the holomorphic components, and C is momentum independent.
"""
import sys, os, json, itertools, time
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(OUT, "..", "stage9"))
from hol import *
import sympy as sp

GN = ["G1", "G2a", "G2b", "G3", "G4a", "G4b"]
MN = ["M1", "M2", "M3", "M4", "M5", "M6"]
NF_ = 2
LAM = Fr(1)
neg = lambda m: tuple(-x for x in m)
add4 = lambda a, b: tuple(x + y for x, y in zip(a, b))
sym = lambda z: sp.Rational(z.re.numerator, z.re.denominator) + sp.I * sp.Rational(z.im.numerator, z.im.denominator)
vv = lambda m, j: GQ(m[2 * j], -m[2 * j + 1])
eps_v = lambda ka, kb: vv(ka, 0) * vv(kb, 1) - vv(ka, 1) * vv(kb, 0)
LETTERS = {"c": 0, "g": 4, "b": "N+3", "be": "N+7"}
SPECT = 8


class Fan:
    _Gsol = None
    def __init__(self, n, a, p1, T):
        self.n, self.a, self.p1 = n, a, p1
        c, acc = [], neg(p1)
        for j in range(n):
            acc = add4(acc, a[j]); c.append(acc)
        self.c = c
        self.p2 = p2 = add4(c[-1], a[n])
        self.p0 = p0 = neg(add4(p1, p2))
        loop = lambda j: 1 if j == 0 else (3 if j == n + 1 else 10 + j)
        col = {p0: (3, 1), p1: (1, 2), p2: (2, 3)}
        for j in range(n + 1):
            col[a[j]] = (loop(j), loop(j + 1))
        for j in range(1, n + 1):
            col[c[j - 1]] = (2, loop(j))
        assert len(col) == 2 * n + 4, "momenta must be distinct"
        col.update({neg(m): (j_, i_) for m, (i_, j_) in list(col.items())})
        h = self.h = Hol(col, NF_)
        S, md, N = h.S, h.md, h.NFH
        self.N = N
        Gc = h.gauge_cubic()
        S3 = h.lin([T.xg[x] for x in GN], [Gc[x] for x in GN])
        for side in "LR":
            for i in range(NF_):
                Mc = h.matter_cubic(i, i, side)
                S3 = h.add(S3, h.lin([T.norm[side] * T.xm[side][x] for x in MN], [Mc[x] for x in MN]))
        self.S2 = h.kinetic()
        self.I = h.add(S3, S.scale(gq(LAM), h.add(h.W1(0, 0, 0), S.scale(gq(-1), h.W2(0, 0, 0)))))
        self.cls = {}
        for j in range(n + 1):
            self.cls[md.idx[a[j]]] = self.cls[md.idx[neg(a[j])]] = f"e{j}"
        for j in range(1, n + 1):
            self.cls[md.idx[c[j - 1]]] = self.cls[md.idx[neg(c[j - 1])]] = f"r{j}"
        for e, m in ((0, p0), (1, p1), (2, p2)):
            self.cls[md.idx[m]] = self.cls[md.idx[neg(m)]] = f"x{e}"
        self.Qcols = {}
        for g in range(S.n):
            img = bracket(S, self.S2, {(g,): gq(1)})
            self.Qcols[g] = {mono[0]: cf for mono, cf in img.items()}
        self.G = self.solve_G([a[0], c[0], p1])
        self.edges = [("e", j) for j in range(n + 1)] + [("r", j) for j in range(1, n + 1)]
        self.mom = {("e", j): a[j] for j in range(n + 1)}
        self.mom.update({("r", j): c[j - 1] for j in range(1, n + 1)})
        self.ops = {lab: self.edge_ops(self.mom[lab]) for lab in self.edges}
        vcl = lambda j: [f"e{j}"] + ([f"r{j}"] if j >= 1 else ["x1"]) + ([f"r{j + 1}"] if j < n else ["x2"])
        self.Iv = [self.restrict(vcl(j)) for j in range(n + 1)]

    def restrict(self, classes):
        want, nn = sorted(classes), self.h.md.n
        return {m: cf for m, cf in self.I.items() if sorted(self.cls[g // nn] for g in m) == want}

    def solve_G(self, test_modes):
        """dbar^* on coordinates (as in stage10/wheel.py): the operator with [Q, G] = q^2"""
        md, N = self.h.md, self.N
        xs = sp.symbols("x1:4 y1:5 X1:4 Y1:5")
        gx, gy, mx, my = xs[0:3], xs[3:7], xs[7:10], xs[10:14]

        def cols(m, sub=None):
            v1, v2 = sym(vv(m, 0)), sym(vv(m, 1))
            base = md.idx[m] * md.n
            out = {}
            for off, x, y in [(0, gx, gy)] + [(4 + 4 * i, mx, my) for i in range(NF_)]:
                f0, f1, f2, f3 = (base + off + j for j in range(4))
                a0, a1, a2, a3 = (base + N + off + j for j in range(4))
                out[f0] = {f1: x[0] * v1, f2: x[0] * v2}
                out[f1] = {f3: x[1] * v2}
                out[f2] = {f3: x[2] * v1}
                out[a3] = {a1: y[0] * v2, a2: y[1] * v1}
                out[a1] = {a0: y[2] * v1}
                out[a2] = {a0: y[3] * v2}
            if sub:
                out = {g: {j: gq(sp.nsimplify(sp.expand(c_.subs(sub)))) for j, c_ in col.items()} for g, col in out.items()}
            return out
        eqs = []
        for m0 in (test_modes if Fan._Gsol is None else []):      # the coefficients are universal: solved once
            Gs = cols(m0)
            q2 = sum(x * x for x in m0)
            base = md.idx[m0] * md.n
            for g in range(base, base + md.n):
                acc = {}
                for j, c_ in Gs.get(g, {}).items():
                    for l, c2 in self.Qcols.get(j, {}).items():
                        acc[l] = acc.get(l, 0) + c_ * sym(c2)
                for j, c_ in self.Qcols.get(g, {}).items():
                    for l, c2 in Gs.get(j, {}).items():
                        acc[l] = acc.get(l, 0) + sym(c_) * c2
                acc[g] = acc.get(g, 0) - sp.Rational(q2.numerator, q2.denominator)
                eqs += [sp.expand(e) for e in acc.values()]
        if Fan._Gsol is None:
            sol = sp.solve([e for e in eqs if e != 0], xs, dict=True)
            assert len(sol) == 1 and len(sol[0]) == len(xs), sol
            Fan._Gsol = sol[0]
        sol = [Fan._Gsol]
        G = {}
        for m in md.modes:
            G.update(cols(m, sol[0]))
        return G

    def edge_ops(self, m):
        h, S, nn = self.h, self.h.S, self.h.md.n
        modes = {h.md.idx[m], h.md.idx[neg(m)]}
        Se = Space(S.par, [(f, a_) for f, a_ in S.pairs if f // nn in modes])
        D0 = Se.laplacian(1)
        DG = S.derivation({g: col for g, col in self.G.items() if g // nn in modes}, 1)
        dP = lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))
        return D0, dP

    def r(self, j):
        return neg(self.p1) if j == 0 else self.c[j - 1]

    def numerator(self, marked):
        kind, m = marked
        val = gq(1)
        skip = {m} if kind == "e" else {m - 1, m}
        for j in range(self.n + 1):
            if j not in skip:
                val = val * eps_v(self.a[j], self.r(j))
        if kind == "r":
            val = val * eps_v(self.a[m - 1], self.a[m])
        return val

    def operator(self, word):
        S, md, N = self.h.S, self.h.md, self.N
        idx = lambda L: (N + int(L[2:]) if isinstance(L, str) else L)
        mono, sgn = (md.gen(SPECT, self.p0),), 1
        for j, L in enumerate(word):
            r_ = S.mmul(mono, (md.gen(idx(LETTERS[L]), self.a[j]),))
            if r_ is None:
                return None
            sgn, mono = sgn * r_[0], r_[1]
        return {mono: gq(sgn)}

    def amplitude(self, O, marked):
        S, nn, n = self.h.S, self.h.md.n, self.n
        F, done = O, set()
        for j in range(n + 1):
            F = S.mul(F, self.Iv[j])
            for lab in [("e", j)] + ([("r", j)] if j >= 1 else []):
                D0, dP = self.ops[lab]
                F = D0(F) if lab == marked else dP(F)
                done.add(f"{lab[0]}{lab[1]}")
            F = {m: cf for m, cf in F.items() if not any(self.cls[g // nn] in done for g in m)}
            if not F:
                return {}
        return {m: cf for m, cf in F.items() if all(self.cls[g // nn][0] == "x" for g in m)}

    def word_of(self, mono):
        N, nn = self.N, self.h.md.n
        names = {0: "c", 4: "g", N + 3: "b", N + 7: "be", SPECT: "R"}
        return " ".join(f"{names.get(g % nn, '#' + str(g % nn))}({self.cls[g // nn]})" for g in mono)


def run(n, a, p1, T):
    fan = Fan(n, a, p1, T)
    res, same_c = {}, True
    for word in itertools.product(LETTERS, repeat=n + 1):
        O = fan.operator(word)
        if O is None:
            continue
        coeffs = {}
        for marked in fan.edges:
            Wc = fan.amplitude(O, marked)
            Nc = fan.numerator(marked)
            coeffs[marked] = {fan.word_of(m): cf / Nc for m, cf in Wc.items()}
        ref = coeffs[fan.edges[0]]
        same_c = same_c and all(coeffs[e] == ref for e in fan.edges)
        if ref or any(coeffs[e] for e in fan.edges):
            res[" ".join(word)] = {f"{e[0]}{e[1]}": {k: repr(v) for k, v in coeffs[e].items()} for e in fan.edges}
    return res, same_c


CFG = [[(Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11)), (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7)),
        (Fr(-3, 4), Fr(2, 9), Fr(1, 6), Fr(-4, 7)), (Fr(5, 8), Fr(-1, 7), Fr(-2, 9), Fr(3, 10))],
       [(Fr(-1, 3), Fr(4, 7), Fr(2, 9), Fr(-3, 5)), (Fr(2, 5), Fr(-1, 6), Fr(1, 4), Fr(3, 8)), (Fr(-1, 2), Fr(2, 7), Fr(1, 9), Fr(-2, 3)),
        (Fr(4, 9), Fr(1, 5), Fr(-3, 8), Fr(2, 11)), (Fr(-2, 7), Fr(3, 4), Fr(1, 10), Fr(-1, 9))]]

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    T = Theory(1, "adjoint")
    log, t0 = {}, time.time()
    results = []
    for i, cfg in enumerate(CFG):
        res, same_c = run(n, cfg[:n + 1], cfg[n + 1], T)
        results.append(res)
        log[f"n = {n}, configuration {i}: W_c / N_c is the same for all {2 * n + 1} positions of the heat kernel"] = same_c
        print(f"configuration {i} done [{time.time() - t0:.0f}s], same for all positions: {same_c}", flush=True)
    log[f"n = {n}: the coefficients do not depend on the momenta"] = results[0] == results[1]
    table = {w: v["e0"] for w, v in results[0].items()}
    log[f"n = {n}: number of input words with a non-zero result"] = len(table)
    log[f"n = {n}: coefficients C (engine letters)"] = table
    for k, v in log.items():
        if isinstance(v, dict):
            print(k)
            for kk, vv_ in v.items():
                print("    ", kk, "->", vv_)
        else:
            print(k, ":", v)
    json.dump(log, open(os.path.join(OUT, f"fan_wick_n{n}.json"), "w"), indent=1, default=str)
