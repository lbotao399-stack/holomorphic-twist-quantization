"""Stage 12: every entry of the table of Q_1, computed directly in the physical theory.

For each ordered pair (X, Y) of letters the operator is  O = Y(-k3) R(p0) X(k1), with X, Y the
closed linear representatives sigma(letter) (fields and antifields) and R a spectator.  The one-loop
supercharge on O is the sum over the position c of the marked edge of the triangles

      W_c = D0^(c) d_P^(a) d_P^(b) ( O I_1 I_2 ),      marked edge: exp(-eps k_c^2) - 1,   others: C(k),

with the full cubic interaction of the gauge-fixed physical theory at both vertices and the physical
gauge fixing operator G0 = q^2 H0^-1 on the propagators (side "phys"), or with the vertices projected
to the holomorphic fields and the gauge dbar^* (side "hol").  Loop and external momenta are symbolic;
the local part is taken with the closed forms of integrals.py.

  class mode : external momenta on the cone w = 0, external legs restricted by rho to the four letters.
               This is the class of Q_1(O) in the cohomology of the linear differential, which is what
               the table of Theorem 23 states.  Output: the coefficients n in
                     tr(R X Y) -> (-1)^{|X||Y|} n/(16 pi^2) (1/2) eps^{ij} tr(R d_i E1 d_j E2).
  raw mode   : general external momenta, all external legs (fields and antifields), physical side only:
               the size of the answer, the regulator constants, and the Ward identity Q^lin(result) = 0.

Letters in the minimal basis:  c = h7 (vector),  b = h6 (vector, the class of lam2^+),
g = h4 (chiral, phib),  be = h7 (chiral, the class of psi1, i.e. HALF the on-shell letter psi1).
"""
import sys, os, json, time, itertools
from phys import *
import integrals as IN

LETTERS = {"c": ("vector", 7, 9, 1), "b": ("vector", 6, NFP + 5, 0), "g": ("chiral", 4, 16, 0), "be": ("chiral", 7, 13, 1)}
#          letter: (model, index in the minimal basis, coordinate used as slot for restricted legs, parity)
SLOTNAME = {slot: L for L, (_, _, slot, _) in LETTERS.items()}
SPECT = 11                                                   # the multiplier B at the mode p0: an even spectator
MODEL_IDX = dict(BLOCKS)
OUT = HERE12


class Table:
    """local parts of q^alpha, as polynomials of the external variables"""

    def __init__(self, holomorphic):
        self.subs = None
        if holomorphic:
            p1S, p2S = external(1, True)[1], external(2, True)[1]
            self.subs = {**{IN.BS[mu]: p1S[mu] for mu in range(4)}, **{IN.CS[mu]: p2S[mu] for mu in range(4)}}
        self.cache = {}

    def get(self, alpha):
        if alpha not in self.cache:
            lp = IN.local_parts(alpha, self.subs)
            self.cache[alpha] = {c_: (from_sym(a), from_sym(b)) for c_, (a, b) in lp.items()}
        return self.cache[alpha]

    def integrate(self, N, c_):
        rat, ell = Poly(), Poly()
        for e, cf in N.t.items():
            A, B = self.get(e[:4])[c_]
            mono = Poly({(0, 0, 0, 0) + e[4:]: cf})
            rat, ell = rat + mono * A, ell + mono * B
        return rat, ell

    def integrate_div(self, N, c_):
        """coefficient of 1/eps"""
        out = Poly()
        for e, cf in N.t.items():
            key = ("div", e[:4])
            if key not in self.cache:
                self.cache[key] = {c2: from_sym(a) for c2, a in IN.divergent_parts(e[:4], self.subs).items()}
            out = out + Poly({(0, 0, 0, 0) + e[4:]: cf}) * self.cache[key][c_]
        return out

    def integrate_bubble(self, N, pair, c_):
        """loop with two edges: (rational part, coefficient of log 2)"""
        rat, l2 = Poly(), Poly()
        for e, cf in N.t.items():
            key = ("bub", pair, e[:4])
            if key not in self.cache:
                self.cache[key] = {c2: (from_sym(a), from_sym(b)) for c2, (a, b) in IN.bubble_parts(e[:4], pair, self.subs).items()}
            A, B = self.cache[key][c_]
            mono = Poly({(0, 0, 0, 0) + e[4:]: cf})
            rat, l2 = rat + mono * A, l2 + mono * B
        return rat, l2


class Setup:
    def __init__(self, holomorphic, g_chiral=0, g_antichiral=Fr(1)):
        self.cp, ok = solve_couplings()
        assert ok, "cubic master equation"
        self.holomorphic = holomorphic
        self.md = md = SymModes(holomorphic)
        self.S = S = md.S
        self.ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
        self.gc = (g_chiral, g_antichiral)
        self.I1 = to_poly(md.vertex(["-k1", "k2", "p1"], self.cp, g_chiral, g_antichiral))
        self.I2 = to_poly(md.vertex(["-k2", "k3", "p2"], self.cp, g_chiral, g_antichiral))
        self.Se = {e: edge_space(md, e) for e in (1, 2, 3)}
        self.DG = {}
        for key in ("G0", "GH"):
            for e in (1, 2, 3):
                T, _ = md.lifted(self.ds, key, ["k%d" % e, "-k%d" % e])
                self.DG[(key, e)] = S.derivation(T, 1)
        one = Poly.const(1)
        U = {g: {g: one} for g in range(S.n)}                 # projection to the holomorphic fields, internal modes
        T, zero = md.lifted(self.ds, "Pi", [s + "k%d" % e for e in (1, 2, 3) for s in ("", "-")])
        U.update(T)
        for g in zero:
            U[g] = {}
        self.R = S.automorphism(U)
        Ux = {g: {g: one} for g in range(S.n)}                # rho on the external legs, letters only
        for m in ("p1", "p2"):
            base = md.idx[m] * NP
            rect = md.rectangular(self.ds, "pip", m)
            for name, idxs in BLOCKS:
                for j in range(len(idxs)):
                    col = rect[name].get(j, {})
                    Ux[base + idxs[j]] = {base + slot: col[h] for L, (model, h, slot, _) in LETTERS.items()
                                          if model == name and h in col}
        self.Rext = S.automorphism(Ux)
        self.table = Table(holomorphic)
        self._v = {}
        self._iota = {}
        self._dh, self._pi, self._x = {}, {}, {}

    def Dh(self, m):
        """the contracting homotopy h' as an odd derivation on the coordinates of one mode"""
        if m not in self._dh:
            self._dh[m] = self.S.derivation(self.md.lifted(self.ds, "hp", [m])[0], 1)
        return self._dh[m]

    def proj(self, m):
        """Pi = sigma rho on the coordinates of one mode"""
        if m not in self._pi:
            U = {g: {g: Poly.const(1)} for g in range(self.S.n)}
            T, zero = self.md.lifted(self.ds, "Pi", [m])
            U.update(T)
            for g in zero:
                U[g] = {}
            self._pi[m] = self.S.automorphism(U)
        return self._pi[m]

    def extra_vertices(self):
        if not self._x:
            md = self.md
            self._x["I0"] = to_poly(md.vertex(["-k1", "k3", "-p0"], self.cp, *self.gc))
            self._x["I3"] = self.Rext(to_poly(md.vertex(["p0", "p1", "p2"], self.cp, *self.gc)))
            modes = {md.idx["p0"], md.idx["-p0"]}
            self._x["Sp0"] = Space(self.S.par, [(f, a) for f, a in self.S.pairs if f // NP in modes])
        return self._x

    def extras(self, X, Y):
        """class mode: the one-loop terms produced by the classical nonlinear dressing of the letters,
             A_X : bubble on (e2, e3) of  sigma^(2)(X) = -h'{I, sigma X}  with sigma(Y)
             A_Y : bubble on (e1, e2) of  sigma^(2)(Y) with sigma(X)
             B   : rho^(2) = -rho rho {I, h' .} applied to the single-leg defect of sigma(X) sigma(Y)
           each as {external monomial: (rational part, coefficient of log 2)}"""
        S, Se, md = self.S, self.Se, self.md
        I1, I2 = self.vertices("phys", True)
        O = self.operator(X, Y)
        DG = {e: self.DG[("G0", e)] for e in (1, 2, 3)}
        D0 = {e: Se[e].laplacian(1) for e in (1, 2, 3)}

        def collect(parts, pair):
            out = {}
            for c_, pol in parts.items():
                for mono, N in pol.items():
                    N = N if isinstance(N, Poly) else Poly.const(N)
                    a, b = self.table.integrate_bubble(N, pair, c_)
                    r0, l0 = out.get(mono, (Poly(), Poly()))
                    out[mono] = (r0 + a, l0 + b)
            return {m_: v for m_, v in out.items() if v[0] or v[1]}
        res = {}
        T1H = S.scale(-1, self.Dh("k2")(cross_bracket(S, Se[1], O, I1)))
        res["A_X"] = collect({2: D0[2](cross_propagator(S, Se[3], DG[3], T1H, I2)),
                              3: self_propagator(S, Se[2], DG[2], cross_bracket(S, Se[3], T1H, I2))}, (2, 3))
        T3H = S.scale(-1, self.Dh("-k2")(cross_bracket(S, Se[3], O, I2)))
        res["A_Y"] = collect({2: D0[2](cross_propagator(S, Se[1], DG[1], T3H, I1)),
                              1: self_propagator(S, Se[2], DG[2], cross_bracket(S, Se[1], T3H, I1))}, (1, 2))
        x = self.extra_vertices()
        Z = collect({3: D0[3](cross_propagator(S, Se[1], DG[1], O, x["I0"])),
                     1: self_propagator(S, Se[3], DG[3], cross_bracket(S, Se[1], O, x["I0"]))}, (1, 3))
        res["single-leg defect Z"] = Z
        B = {}
        for k in (0, 1):
            Zk = {m_: v[k] for m_, v in Z.items() if v[k]}
            Bk = S.scale(-1, bracket(x["Sp0"], x["I3"], self.Dh("-p0")(Zk))) if Zk else {}
            for m_, cf in Bk.items():
                pair = list(B.get(m_, (Poly(), Poly())))
                pair[k] = pair[k] + (cf if isinstance(cf, Poly) else Poly.const(cf))
                B[m_] = tuple(pair)
        res["B"] = {m_: v for m_, v in B.items() if v[0] or v[1]}
        return res

    def vertices(self, side, restrict):
        key = (side, restrict)
        if key not in self._v:
            I1, I2 = self.I1, self.I2
            if side == "hol":
                I1, I2 = self.R(I1), self.R(I2)
            if restrict:
                I1, I2 = self.Rext(I1), self.Rext(I2)
            self._v[key] = (I1, I2)
        return self._v[key]

    def letter(self, L, m):
        model, h, slot, par = LETTERS[L]
        if m not in self._iota:
            self._iota[m] = self.md.rectangular(self.ds, "iotap", m)
        col = self._iota[m][model].get(h, {})
        base, idxs = self.md.idx[m] * NP, MODEL_IDX[model]
        return {(base + idxs[i],): cf for i, cf in col.items()}

    def operator(self, X, Y, dX=(), dY=()):
        """Y(-k3) R(p0) X(k1); dX, dY: holomorphic derivatives d_k on the letters (k = 0, 1)"""
        S = self.S
        Rp = {(self.md.gen(SPECT, "p0"),): Poly.const(1)}
        O = S.mul(S.mul(self.letter(Y, "-k3"), Rp), self.letter(X, "k1"))
        if dX or dY:
            hv = lambda mom: (-(mom[2] + mom[3] * II), -(mom[0] - mom[1] * II))       # v_1, v_2 of a momentum
            f = Poly.const(1)
            for k in dX:
                f = f * hv(self.md.mom["k1"])[k]
            for k in dY:
                f = f * hv(self.md.mom["-k3"])[k]
            O = {m_: cf * f for m_, cf in O.items()}
        return O

    def triangle(self, X, Y, side, restrict, dX=(), dY=()):
        """{external monomial: {placement: numerator}}"""
        S, Se = self.S, self.Se
        I1, I2 = self.vertices(side, restrict)
        O = self.operator(X, Y, dX, dY)
        gkey = "G0"
        if side == "hol":
            O, gkey = self.R(O), "GH"
        DG = {e: self.DG[(gkey, e)] for e in (1, 2, 3)}
        T1P = cross_propagator(S, Se[1], DG[1], O, I1)
        T1K = cross_bracket(S, Se[1], O, I1)
        UPP = cross_propagator(S, Se[3], DG[3], T1P, I2)
        UKP = cross_propagator(S, Se[3], DG[3], T1K, I2)
        UPK = cross_bracket(S, Se[3], T1P, I2)
        W = {1: self_propagator(S, Se[2], DG[2], UKP), 2: Se[2].laplacian(1)(UPP), 3: self_propagator(S, Se[2], DG[2], UPK)}
        ext = {self.md.idx[m] for m in ("p0", "p1", "p2")}
        out = {}
        for c_, pol in W.items():
            for mono, cf in pol.items():
                assert all(g // NP in ext for g in mono), "internal legs left over"
                out.setdefault(mono, {})[c_] = cf
        sizes = {"I1": len(I1), "I2": len(I2), "T1P": len(T1P), "T1K": len(T1K), "UPP": len(UPP), "UKP": len(UKP), "UPK": len(UPK)}
        return out, sizes

    def local(self, X, Y, side, restrict, dX=(), dY=()):
        """{external monomial: (rational part, coefficient of log(3/2))}: sum over the three placements, units 1/(16 pi^2)"""
        num, sizes = self.triangle(X, Y, side, restrict, dX, dY)
        res, deg = {}, 0
        for mono, by_c in num.items():
            rat, ell = Poly(), Poly()
            for c_, N in by_c.items():
                N = N if isinstance(N, Poly) else Poly.const(N)
                deg = max([deg] + [sum(e[:4]) for e in N.t])
                a, b = self.table.integrate(N, c_)
                rat, ell = rat + a, ell + b
            if rat or ell:
                res[mono] = (rat, ell)
        self.last_numerators = num
        return res, sizes, deg

    def divergent(self, num):
        """coefficient of 1/eps of the same triangles"""
        out = {}
        for mono, by_c in num.items():
            acc = Poly()
            for c_, N in by_c.items():
                acc = acc + self.table.integrate_div(N if isinstance(N, Poly) else Poly.const(N), c_)
            if acc:
                out[mono] = acc
        return out

    def word(self, mono, slots=True):
        out = []
        for g in mono:
            m, A = self.md.mode_of(g), g % NP
            nm = (SLOTNAME.get(A, ALLNAMES[A]) if (slots and m != "p0") else ALLNAMES[A])
            out.append(("R" if m == "p0" else nm) + {"p1": "(x1)", "p2": "(x2)", "p0": "(x0)"}[m])
        return " ".join(out)


_SETUP = {}
def get_setup(holomorphic):
    if holomorphic not in _SETUP:
        _SETUP[holomorphic] = Setup(holomorphic)
    return _SETUP[holomorphic]


def class_entry(pair):
    """both sides, class mode"""
    X, Y = pair
    t0 = time.time()
    su = get_setup(True)
    eps_v = PV[1][0] * PV[2][1] - PV[1][1] * PV[2][0]
    out = {"pair": f"{X},{Y}"}
    for side in ("phys", "hol"):
        res, sizes, deg = su.local(X, Y, side, True)
        entry = {}
        for mono, (rat, ell) in sorted(res.items()):
            cf = rat.t.get((0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0), gq(0))            # coefficient of vB1 vC2
            n = cf * gq(2)
            ok = not (rat - eps_v * (n * gq(Fr(1, 2)))) and not ell
            entry[su.word(mono)] = repr(n) if ok else {"rational part": repr(rat), "log(3/2) part": repr(ell)}
        out[side] = entry
        out[side + " sizes"] = sizes
        out[side + " numerator degree in the loop momentum"] = deg
    ex = su.extras(X, Y)
    out["dressing terms"] = {k: ("0" if not v else {su.word(m_): [repr(a), repr(b)] for m_, (a, b) in v.items()}) for k, v in ex.items()}
    out["seconds"] = round(time.time() - t0, 1)
    return out


def segment_weight(dX, dY):
    """int_{0<=s<=t<=1} prod_{k in dX} [(1-s) vB_k + (1-t) vC_k] prod_{l in dY} [s vB_l + t vC_l]:
    the derivative structure of Theorem 22, as a polynomial in the external holomorphic momenta"""
    s_, t_ = sp.symbols("s t")
    vB, vC = (SV[1][0], SV[1][1]), (SV[2][0], SV[2][1])
    e = sp.Integer(1)
    for k in dX:
        e *= (1 - s_) * vB[k] + (1 - t_) * vC[k]
    for l_ in dY:
        e *= s_ * vB[l_] + t_ * vC[l_]
    return from_sym(sp.expand(sp.integrate(sp.integrate(sp.expand(e), (s_, 0, t_)), (t_, 0, 1))))


DERIVS = [((), ())] + [((k,), ()) for k in (0, 1)] + [((), (k,)) for k in (0, 1)] + \
         [((0, 0), ()), ((0, 1), ()), ((), (0, 0)), ((), (0, 1)), ((0,), (0,)), ((0,), (1,)), ((1,), (0,))]


def deriv_entry(pair):
    """class mode with holomorphic derivatives on the letters: physical = holomorphic = Theorem 22"""
    X, Y = pair
    t0 = time.time()
    su = get_setup(True)
    eps_v = PV[1][0] * PV[2][1] - PV[1][1] * PV[2][0]
    base, _, _ = su.local(X, Y, "hol", True)
    n = {m_: rat.t.get((0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0), gq(0)) * gq(2) for m_, (rat, ell) in base.items()}
    out = {"pair": f"{X},{Y}", "patterns": {}, "physical = holomorphic": True, "holomorphic = Theorem 22": True, "no log(3/2)": True}
    for dX, dY in DERIVS:
        ph, _, _ = su.local(X, Y, "phys", True, dX, dY)
        ho, _, _ = su.local(X, Y, "hol", True, dX, dY)
        same = set(ph) == set(ho) and all(not (ph[m_][0] - ho[m_][0]) and not (ph[m_][1] - ho[m_][1]) for m_ in ph)
        wgt = segment_weight(dX, dY)
        thm = set(ho) == set(n) and all(not (ho[m_][0] - eps_v * wgt * n[m_]) for m_ in ho)
        nolog = all(not v[1] for v in ph.values())
        out["patterns"][f"dX={list(dX)} dY={list(dY)}"] = [bool(same), bool(thm), bool(nolog)]
        out["physical = holomorphic"] &= bool(same); out["holomorphic = Theorem 22"] &= bool(thm); out["no log(3/2)"] &= bool(nolog)
    out["seconds"] = round(time.time() - t0, 1)
    return out


def to_cone(P):
    """substitute the cone parametrisation (w = 0) for the general external momenta"""
    p1, p2 = external(1, True)[0], external(2, True)[0]
    out = Poly()
    for e, cf in P.t.items():
        assert not any(e[:4])
        term = Poly.const(cf)
        for mu in range(4):
            for _ in range(e[4 + mu]):
                term = term * p1[mu]
            for _ in range(e[8 + mu]):
                term = term * p2[mu]
        out = out + term
    return out


def raw_entry(pair):
    """physical side, all components, general momenta"""
    X, Y = pair
    t0 = time.time()
    su = get_setup(False)
    S, md = su.S, su.md
    res, sizes, deg = su.local(X, Y, "phys", False)
    Tq, _ = md.lifted(su.ds, "M_tw", ["p1", "p2"])
    Q = S.derivation(Tq, 1)
    rat = {m_: a for m_, (a, b) in res.items() if a}
    ell = {m_: b for m_, (a, b) in res.items() if b}
    legs = sorted({su.word(m_, slots=False) for m_ in res})
    # the class contained in the raw result: rho on the external legs, then the cone w = 0
    eps_v = PV[1][0] * PV[2][1] - PV[1][1] * PV[2][0]
    cls, cls_ok = {}, True
    ratR, ellR = su.Rext(rat), su.Rext(ell)
    for m_ in sorted(set(ratR) | set(ellR)):
        a = to_cone(ratR[m_]) if m_ in ratR else Poly()
        b = to_cone(ellR[m_]) if m_ in ellR else Poly()
        n = a.t.get((0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0), gq(0)) * gq(2)
        good = not (a - eps_v * (n * gq(Fr(1, 2)))) and not b
        cls_ok = cls_ok and good
        if n or not good:
            cls[su.word(m_)] = repr(n) if good else "not of the form n eps(v_B, v_C)"
    af = lambda m_: sum(1 for g in m_ if md.mode_of(g) != "p0" and g % NP >= NFP)
    hp1, hp2, P1, P2 = su.Dh("p1"), su.Dh("p2"), su.proj("p1"), su.proj("p2")
    H2 = lambda Xp: S.scale(Fr(1, 2), S.add(hp1(Xp), hp2(Xp), P1(hp2(Xp)), hp1(P2(Xp)))) if Xp else {}
    ct, ct_l = H2(rat), H2(ell)
    ident = not S.sub(S.add(Q(ct), P1(P2(rat))), rat) and not S.sub(S.add(Q(ct_l), P1(P2(ell))), ell)
    div = su.divergent(su.last_numerators)
    divR = su.Rext(div)
    div_class = any(to_cone(cf if isinstance(cf, Poly) else Poly.const(cf)) for cf in divR.values())
    out = {"pair": f"{X},{Y}", "components (external monomials)": len(res),
           "components with an antifield leg": sum(1 for m_ in res if af(m_)),
           "components carrying log(3/2)": len(ell),
           "numerator degree in the loop momentum": deg,
           "terms of the rational part": sum(len(a.t) for a in rat.values()),
           "Q_lin(rational part) = 0": not Q(rat), "Q_lin(log(3/2) part) = 0": not Q(ell),
           "class of the raw result": cls, "log(3/2) part has no class": cls_ok,
           "raw = sigma sigma rho rho (raw) + Q_lin(counterterm), counterterm = H2(raw)": ident,
           "components of the counterterm (rational, log(3/2))": [len(ct), len(ct_l)],
           "power-divergent part: components with 1/eps": len(div), "Q_lin(1/eps part) = 0": not Q(div),
           "1/eps part has a class": bool(div_class),
           "legs of the 1/eps part": sorted({su.word(m_, slots=False) for m_ in div}),
           "antifield legs": sorted({ALLNAMES[g % NP] for m_ in res for g in m_ if md.mode_of(g) != "p0" and g % NP >= NFP}),
           "legs": legs, "sizes": sizes, "seconds": round(time.time() - t0, 1)}
    return out


if __name__ == "__main__":
    import multiprocessing as mp
    mode = sys.argv[1] if len(sys.argv) > 1 else "class"
    pairs = list(itertools.product(LETTERS, repeat=2))
    if len(sys.argv) > 2:
        pairs = [tuple(a.split(",")) for a in sys.argv[2:]]
    t0 = time.time()
    worst = IN.check_closed_forms()
    print(f"closed forms of J and H confirmed numerically, largest deviation {worst:.1e}", flush=True)
    fn = {"class": class_entry, "raw": raw_entry, "deriv": deriv_entry}[mode]
    with mp.Pool(min(int(os.environ.get("TWIST_WORKERS", 2)), len(pairs))) as pool:
        results = []
        for r in pool.imap_unordered(fn, pairs):
            results.append(r)
            print(f"{r['pair']:8s} done ({r['seconds']}s, total {time.time() - t0:.0f}s)", flush=True)
    results.sort(key=lambda r: [list(LETTERS).index(a) for a in r["pair"].split(",")])
    log = {"closed forms, largest numerical deviation": worst, "entries": results}
    json.dump(log, open(os.path.join(OUT, f"entries_{mode}.json"), "w"), indent=1)
    for r in results:
        if mode == "class":
            print(r["pair"], "| phys:", r["phys"], "| hol:", r["hol"])
        elif mode == "deriv":
            print(r["pair"], "| physical = holomorphic:", r["physical = holomorphic"], "| holomorphic = Theorem 22:", r["holomorphic = Theorem 22"],
                  "| no log(3/2):", r["no log(3/2)"])
        else:
            print({k: v for k, v in r.items() if k not in ("legs", "sizes")})
