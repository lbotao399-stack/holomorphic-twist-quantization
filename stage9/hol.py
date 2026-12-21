"""Holomorphic BF theory on C^2 coupled to nf matrix-valued beta-gamma systems,
written directly in components on momentum modes (engine of stages 2 and 4).

Fields per mode (matrix valued, colour-ordered):
  gauge   A = (c, A_1, A_2, a)          a = A^{0,2},  A_k = components of A^{0,1}
          B = (B22, B21^1, B21^2, B20)  BV partners of (c, A_1, A_2, a)
  matter  gamma_i = (g0, g_1, g_2, g3)  g0 = gamma^{0,0}, g3 = gamma^{0,2}
          beta_i  = (b22, b21^1, b21^2, b20)   partners of (g0, g_1, g_2, g3)
Momenta: w_k = m_{2k} + i m_{2k+1} (antiholomorphic), v_k = m_{2k} - i m_{2k+1}.
Read the interaction from form products and compare with the master equation.
"""
import sys, os
HERE9 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE9, "..", "stage4"))
from color import *                      # CF, trace, Modes, II, Fr, gq, GQ
from form_action import form_products, dolbeault_adjoint
from sym import bracket
from check_sym import only


def dw(X, k):
    return (-II) * (X.d(2 * k) + II * X.d(2 * k + 1))


def dv(X, k):
    return (-II) * (X.d(2 * k) - II * X.d(2 * k + 1))


def echelon(vectors):
    """rank and kernel of a list of sparse vectors (dicts key -> GQ).
    kernel: list of dicts {index: coefficient} with sum_k x_k vectors[k] = 0"""
    piv, kernel = {}, []
    for k, v in enumerate(vectors):
        v, combo = dict(v), {k: gq(1)}
        while v:
            key = min(v)
            if key not in piv:
                piv[key] = (v, combo)
                break
            pv, pc = piv[key]
            f = v[key] / pv[key]
            for kk, val in pv.items():
                nv = v.get(kk, gq(0)) - f * val
                if nv:
                    v[kk] = nv
                else:
                    v.pop(kk, None)
            for kk, val in pc.items():
                nc = combo.get(kk, gq(0)) - f * val
                if nc:
                    combo[kk] = nc
                else:
                    combo.pop(kk, None)
        else:
            kernel.append(combo)
    return len(piv), kernel


class Hol:
    def __init__(self, colour, nf):
        self.nf = nf
        N = self.NFH = 4 + 4 * nf
        par_f = [1, 0, 0, 1] + [0, 1, 1, 0] * nf
        self.md = Modes(colour, 2 * N, par_f + [1 - p for p in par_f], N)
        self.S = self.md.S
        F = self.md.field
        self.c, self.A, self.a = F(0), [F(1), F(2)], F(3)
        self.B22, self.B21, self.B20 = F(N), [F(N + 1), F(N + 2)], F(N + 3)
        self.g0 = [F(4 + 4 * i) for i in range(nf)]
        self.g1 = [[F(5 + 4 * i), F(6 + 4 * i)] for i in range(nf)]
        self.g3 = [F(7 + 4 * i) for i in range(nf)]
        self.b22 = [F(N + 4 + 4 * i) for i in range(nf)]
        self.b21 = [[F(N + 5 + 4 * i), F(N + 6 + 4 * i)] for i in range(nf)]
        self.b20 = [F(N + 7 + 4 * i) for i in range(nf)]

    def tr(self, X):
        return trace(self.S, X)

    def add(self, *ps):
        return self.S.add(*ps) if ps else {}

    # ---------------- free action ----------------
    def kinetic(self):
        t, A, c = self.tr, self.A, self.c
        out = self.add(t(self.B20 * (dw(A[1], 0) - dw(A[0], 1))), *[t(self.B21[k] * dw(c, k)) for k in range(2)])
        for i in range(self.nf):
            out = self.add(out, self.K2(i, i), self.K1(i, i))
        return out

    # ---------------- named structures ----------------
    def K1(self, i, j):
        return self.add(*[self.tr(self.b21[i][k] * dw(self.g0[j], k)) for k in range(2)])

    def K2(self, i, j):
        return self.tr(self.b20[i] * (dw(self.g1[j][1], 0) - dw(self.g1[j][0], 1)))

    def gauge_cubic(self):
        t, A, c, a = self.tr, self.A, self.c, self.a
        return {
            "G1": t(self.B22 * (c * c)),
            "G2a": self.add(*[t(self.B21[k] * (c * A[k])) for k in range(2)]),
            "G2b": self.add(*[t(self.B21[k] * (A[k] * c)) for k in range(2)]),
            "G3": t(self.B20 * (A[0] * A[1] - A[1] * A[0])),
            "G4a": t(self.B20 * (c * a)),
            "G4b": t(self.B20 * (a * c)),
        }

    def matter_cubic(self, i, j, side):
        """the six components of <beta_i, A gamma_j> (side 'L') or <beta_i, gamma_j A> (side 'R')"""
        t, A, c, a = self.tr, self.A, self.c, self.a
        m = (lambda X, Y: X * Y) if side == "L" else (lambda X, Y: Y * X)
        g0, g1, g3 = self.g0[j], self.g1[j], self.g3[j]
        b22, b21, b20 = self.b22[i], self.b21[i], self.b20[i]
        return {
            "M1": t(b22 * m(c, g0)),
            "M2": self.add(*[t(b21[k] * m(c, g1[k])) for k in range(2)]),
            "M3": self.add(*[t(b21[k] * m(A[k], g0)) for k in range(2)]),
            "M4": t(b20 * m(c, g3)),
            "M5": t(b20 * m(a, g0)),
            "M6": t(b20 * (m(A[0], g1[1]) - m(A[1], g1[0]))),
        }

    def W1(self, i, j, k):
        return self.tr(self.g3[i] * (self.g0[j] * self.g0[k]))

    def W2(self, i, j, k):
        g1 = self.g1
        return self.tr(g1[i][0] * (g1[j][1] * self.g0[k]) - g1[i][1] * (g1[j][0] * self.g0[k]))

    def lin(self, coeffs, pols):
        ps = [self.S.scale(c_, p) for c_, p in zip(coeffs, pols) if c_]
        return self.add(*ps) if ps else {}


def solve_linear(h, S2, pols):
    """coefficients x with {S2, sum x_j pols_j} = 0 (kernel basis as lists)"""
    vs = [{m: cf for m, cf in bracket(h.S, S2, p).items()} for p in pols]
    rk, ker = echelon(vs)
    return [[k.get(j, gq(0)) for j in range(len(pols))] for k in ker]


def mode_sets():
    P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    neg = lambda m: tuple(-x for x in m)
    Lm = tuple(a + b for a, b in zip(P, K))
    col3 = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
    Q3 = (Fr(1, 4), Fr(-2, 3), Fr(3, 7), Fr(1, 5))
    P4 = tuple(-(a + b + c) for a, b, c in zip(P, K, Q3))
    s = tuple(a + b for a, b in zip(P, K))
    t = tuple(a + b for a, b in zip(K, Q3))
    col4 = {P: (1, 2), K: (2, 3), Q3: (3, 4), P4: (4, 1), s: (1, 3), t: (2, 4)}
    col4.update({neg(m): (j, i) for m, (i, j) in list(col4.items())})
    return col3, col4, [P, K, Q3, P4]


class Theory:
    """the two mode sets with the solved action; matter = 'adjoint', 'left' or 'none'"""

    def __init__(self, nf, matter="adjoint"):
        col3, col4, self.ext = mode_sets()
        self.h3, self.h4 = Hol(col3, nf), Hol(col4, nf)
        self.nf, self.matter, self.log = nf, matter, {}
        gnames = ["G1", "G2a", "G2b", "G3", "G4a", "G4b"]
        mnames = ["M1", "M2", "M3", "M4", "M5", "M6"]
        h = self.h3
        S2 = h.kinetic()
        self.log["free action: {S2,S2} = 0"] = not bracket(h.S, S2, S2)
        G = h.gauge_cubic()
        kg = solve_linear(h, S2, [G[n] for n in gnames])
        self.log["gauge cubic: dimension of the solution space"] = len(kg)
        xg = kg[0]
        xg = [x / xg[0] for x in xg]                        # coefficient of tr(B22 c c) set to 1
        gauge, matter_rows, signs = form_products()
        assert xg == gauge
        self.xg = dict(zip(gnames, gauge))
        sols = {}
        for side in "LR":
            pols = [h.add(*[h.matter_cubic(i, i, side)[n] for i in range(nf)]) for n in mnames] if nf else []
            km = solve_linear(h, S2, pols) if nf else []
            self.log[f"matter cubic ({side}): dimension of the solution space"] = len(km)
            if km:
                assert [x / km[0][0] for x in km[0]] == matter_rows[side]
                sols[side] = matter_rows[side]
        self.xm = {s_: dict(zip(mnames, v)) for s_, v in sols.items()}
        # quartic master equation fixes the normalisation of each action relative to the gauge vertex
        self.norm = {}
        h4 = self.h4
        G4 = h4.gauge_cubic()
        S3g4 = h4.lin([self.xg[n] for n in gnames], [G4[n] for n in gnames])
        self.log["gauge quartic: {S3,S3} = 0"] = not only(h4.md, bracket(h4.S, S3g4, S3g4), self.ext)
        for side in sols:
            m4 = h4.add(*[h4.lin([self.xm[side][n] for n in mnames], [h4.matter_cubic(i, i, side)[n] for n in mnames])
                          for i in range(nf)])
            a_ = only(h4.md, bracket(h4.S, S3g4, m4), self.ext)
            b_ = only(h4.md, bracket(h4.S, m4, m4), self.ext)
            # 2 u {S3g, m} + u^2 {m, m} = 0
            key = next(iter(b_))
            u = gq(-2) * a_[key] / b_[key]
            chk = h4.S.add(h4.S.scale(gq(2) * u, a_), h4.S.scale(u * u, b_))
            self.log[f"matter quartic ({side}): normalisation fixed, equation holds"] = not chk
            assert signs[side] == u
            self.norm[side] = signs[side]
        sides = {"adjoint": "LR", "left": "L", "none": ""}[matter]
        self.sides = sides

        def build(hh):
            Gc = hh.gauge_cubic()
            S3 = hh.lin([self.xg[n] for n in gnames], [Gc[n] for n in gnames])
            for side in sides:
                for i in range(nf):
                    Mc = hh.matter_cubic(i, i, side)
                    S3 = hh.add(S3, hh.lin([self.norm[side] * self.xm[side][n] for n in mnames], [Mc[n] for n in mnames]))
            return hh.kinetic(), S3
        self.S2_3, self.S3_3 = build(self.h3)
        self.S2_4, self.S3_4 = build(self.h4)
        full4 = only(h4.md, bracket(h4.S, self.S3_4, self.S3_4), self.ext)
        self.log["full action: quartic master equation"] = not full4
        d3 = bracket(h.S, h.add(self.S2_3, self.S3_3), h.add(self.S2_3, self.S3_3))
        self.log["full action: master equation through arity three"] = not {m: v for m, v in d3.items() if len(m) <= 3}
        self.W3, self.W4 = {}, {}

    def set_potential(self, W3, W4):
        self.W3, self.W4 = W3, W4

    def dvec(self, X3, X4):
        """the differential {S, X}: arity <= 3 on the three-point set, arity 4 on the four-point set"""
        h3, h4 = self.h3, self.h4
        Stot = h3.add(self.S2_3, self.S3_3, self.W3)
        d3 = bracket(h3.S, Stot, X3)
        out = {("3", m): cf for m, cf in d3.items() if len(m) <= 3}
        X4c = {m: cf for m, cf in X4.items() if len(m) == 3}
        if X4c:
            d4 = only(h4.md, bracket(h4.S, h4.add(self.S3_4, self.W4), X4c), self.ext)
            out.update({("4", m): cf for m, cf in d4.items()})
        return out
