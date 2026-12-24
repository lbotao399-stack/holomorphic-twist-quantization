#!/usr/bin/env python3
"""Stage 34 / gauge_family: exactness with LOCAL primitives for functionals with one generator per mode.

The engine homotopy K (stage31 ol_engine.homotopy_K) gives  O = M(K O) + Pi..Pi O  for M-closed O, where
Pi = iota pi projects onto the image of the holomorphic complex (E_hol, D_H = pi M iota).  Pi..Pi O = 0 is
sufficient for M-exactness but not necessary: Pi..Pi O = iota*(t) with t = pi_w(O) a D_H-closed functional on
E_hol, and t may be D_H-exact with a polynomial primitive.  D_H is linear in the antiholomorphic momenta,
D_H = z_1 A_1 + z_2 A_2 (z_1 = i q_1 - q_2, z_2 = q_0 - i q_3; stage22 'Dolbeault_momentum_dependence'), on two free
rank-one exterior modules ('two_free_rank_one_exterior_modules').  With the dual contractions B_i
(A_i B_j + B_j A_i = delta_ij) the Koszul homotopy  h = sum_{v,i} B^v_i d/dz_i(v)  over the independent momenta v of
the modes obeys  L := D_H h + h D_H = (z-Euler) + sum B A, diagonalizable with eigenvalues 0, 1, 2, ...;
L commutes with D_H and h, so a closed t splits as  t = P_0 t + D_H( r(L) h t ),  r(lambda) = 1/lambda on the
nonzero eigenvalues.  P_0 t (z-degree 0, top exterior degree) is the cohomology class.  Then
     O = M( K O + iota*(r(L) h t) ) + iota*(P_0 t),
an exact identity checked on every use.
"""
import itertools
import sympy as sp

import sigma_engine as SE
from sigma_engine import E, QP, DATA, Exact

NP = E.NP
REP = QP.REP
BLOCK = QP.BLOCK


def _setup():
    for kind, d in DATA.items():
        DH = (d["pi"] * d["M"] * d["iota"]).applyfunc(sp.expand)
        Q = E.MC.free.Q
        A1, A2 = (-DH.diff(Q[2])).applyfunc(sp.expand), DH.diff(Q[0]).applyfunc(sp.expand)
        assert all(sp.expand(x) == 0 for x in DH - (sp.I * Q[1] - Q[2]) * A1 - (Q[0] - sp.I * Q[3]) * A2)
        # exterior basis: generators j, k with basis {e, A1 e, A2 e, A1 A2 e}
        cols = None
        for j in range(8):
            for k in range(j + 1, 8):
                ej, ek = sp.eye(8)[:, j], sp.eye(8)[:, k]
                C = sp.Matrix.hstack(ej, A1 * ej, A2 * ej, A1 * A2 * ej, ek, A1 * ek, A2 * ek, A1 * A2 * ek)
                if C.det() != 0:
                    cols = C
                    break
            if cols is not None:
                break
        C = cols
        Ci = C.inv()
        Bu1, Bu2 = sp.zeros(8), sp.zeros(8)
        for o in (0, 4):                       # u_0 = e, u_1 = A1 e, u_2 = A2 e, u_12 = A1 A2 e
            Bu1[o + 0, o + 1] = 1              # B1 u_1 = u_0
            Bu1[o + 2, o + 3] = 1              # B1 u_12 = u_2
            Bu2[o + 0, o + 2] = 1              # B2 u_2 = u_0
            Bu2[o + 1, o + 3] = -1             # B2 u_12 = -u_1
        B1, B2 = (C * Bu1 * Ci).applyfunc(sp.nsimplify), (C * Bu2 * Ci).applyfunc(sp.nsimplify)
        for (Ai, Bi) in ((A1, B1), (A2, B2)):
            assert all(sp.expand(x) == 0 for x in Ai * Bi + Bi * Ai - sp.eye(8))
        assert all(sp.expand(x) == 0 for x in A1 * B2 + B2 * A1) and all(sp.expand(x) == 0 for x in A2 * B1 + B1 * A2)
        assert all(sp.expand(x) == 0 for x in B1 * B1) and all(sp.expand(x) == 0 for x in B1 * B2 + B2 * B1)
        n = d["M"].shape[0]
        idx = [BLOCK[kind].index(REP[(kind, col)]) for col in range(8)]
        for name, Mx in (("DH40", DH), ("B1_40", B1), ("B2_40", B2)):
            big = sp.zeros(n)
            for a in range(8):
                for b in range(8):
                    if Mx[a, b] != 0:
                        big[idx[a], idx[b]] = Mx[a, b]
            d[name] = big
        # pi to the representative generators, and iota back (as n x n matrices on coordinate functions)
        pw = sp.zeros(n)
        io = sp.zeros(n)
        for col in range(8):
            for j in range(n):
                if d["pi"][col, j] != 0:
                    pw[idx[col], j] = d["pi"][col, j]
                if d["iota"][j, col] != 0:
                    io[j, idx[col]] = d["iota"][j, col]
        d["piw40"], d["iota40"] = pw, io


_setup()


def _deriv(md, key, modes):
    return md.S.derivation(md.lifted(DATA, key, list(modes))[0], 1)


def _auto(md, key, modes):
    S = md.S
    image = {g: {g: Exact.const(1)} for g in range(S.n)}
    cols, zeros = md.lifted(DATA, key, list(modes))
    image.update(cols)
    image.update({g: {} for g in zeros})
    return S.automorphism(image)


def _variables(md, modes):
    """Right-inverse weights for differentiation in the independent momenta b,c."""
    coefficients = [md.coef[m] for m in modes]
    assert all(a == 0 for a, _, _ in coefficients)
    columns = [i for i in (1, 2) if any(row[i] for row in coefficients)]
    matrix = sp.Matrix([[row[i] for i in columns] for row in coefficients])
    dual = matrix * (matrix.T * matrix).inv()
    return {('b', 'c')[i-1]: [(m, dual[j, k]) for j, m in enumerate(modes) if dual[j, k]]
            for k, i in enumerate(columns)}


def _dz(poly, v, i):
    syms = E.BSYM if v == "b" else E.CSYM
    out = {}
    for mono, c in poly.items():
        s = c.sym()
        if i == 0:     # d/dz_1, z_1 = i q_1 - q_2
            ds = -sp.I / 2 * sp.diff(s, syms[1]) - sp.Rational(1, 2) * sp.diff(s, syms[2])
        else:          # d/dz_2, z_2 = q_0 - i q_3
            ds = sp.Rational(1, 2) * sp.diff(s, syms[0]) + sp.I / 2 * sp.diff(s, syms[3])
        ds = sp.expand(ds)
        if ds != 0:
            out[mono] = Exact.const(ds)
    return out


class HoloSolver:
    def __init__(self, md, modes):
        self.md, self.modes = md, list(modes)
        S = md.S
        self.S = S
        self.M = E.free_derivation(md, self.modes)
        self.K = E.homotopy_K(md, self.modes)
        self.Pi = E.pi_automorphism(md, self.modes)
        self.piw = _auto(md, "piw40", self.modes)
        self.iota = _auto(md, "iota40", self.modes)
        self.D = _deriv(md, "DH40", self.modes)
        self.vars = _variables(md, self.modes)
        self.B = {}
        for v, lst in self.vars.items():
            for i, key in enumerate(("B1_40", "B2_40")):
                ders = [(al, _deriv(md, key, [m])) for m, al in lst]
                self.B[(v, i)] = ders

    def h(self, t):
        S = self.S
        out = {}
        for (v, i), ders in self.B.items():
            dt = _dz(t, v, i)
            if not dt:
                continue
            for al, Bd in ders:
                out = S.add(out, S.scale(Exact.const(al), Bd(dt)))
        return S.clean(out)

    def L(self, t):
        return self.S.clean(self.S.add(self.D(self.h(t)), self.h(self.D(t))))

    def split(self, t, kmax=8):
        """t (D-closed) -> (class P_0 t, primitive f) with t = P_0 t + D f; checked"""
        S = self.S
        # r(L) with r(0) = 0, r(l) = 1/l (l = 1..kmax) and P_0 = prod (L - l)/(-l), by Lagrange interpolation
        lam = sp.Symbol("lam")
        pts = list(range(kmax + 1))
        r = sp.interpolate([(0, 0)] + [(l, sp.Rational(1, l)) for l in pts[1:]], lam)
        p0 = sp.interpolate([(0, 1)] + [(l, 0) for l in pts[1:]], lam)

        def apply_poly(poly_l, x):
            coeffs = sp.Poly(poly_l, lam).all_coeffs()
            acc = {}
            for cf in coeffs:                     # Horner
                acc = S.add(self.L(acc) if acc else {}, S.scale(Exact.const(cf), x))
            return S.clean(acc)

        ht = self.h(t)
        f = apply_poly(r, ht)
        cls = apply_poly(p0, t)
        ok = not S.clean(S.sub(S.add(cls, self.D(f)), t))
        # P_0 is a projector onto ker L only if kmax bounds the spectrum: check L(cls) = 0
        ok_spec = not self.L(cls)
        return cls, f, ok and ok_spec

    def primitive(self, O):
        """M-closed O -> (F, class) with O = M F + iota*(class); exact check returned"""
        S = self.S
        assert not S.clean(self.M(O)), "not M-closed"
        KO = self.K(O)
        t = S.clean(self.piw(O))
        assert not S.clean(self.D(t)), "pi_w(O) not D_H-closed"
        cls, f, ok = self.split(t)
        F = S.add(KO, self.iota(f))
        resid = S.clean(S.sub(S.add(self.M(F), self.iota(cls)), O))
        return F, cls, ok and not resid
