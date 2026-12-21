"""Stage 21 engine: the twisted N=4 theory in N=1 language, with DYNAMICAL gauge fields, at one loop.

Copy of the Stage 12 engine (stage12/phys.py) with THREE adjoint chiral multiplets and the N=4 superpotentials
    W = tr Phi_1 [Phi_2, Phi_3],   Wbar = tr Phibar_1 [Phibar_2, Phibar_3],
twisted at xi0 = (1,0), in BV form on colour-ordered momentum modes, gauge Psi = tr c'(d.V + iD).
Per mode: 12 vector and 3 x 8 chiral fields and their antifields (72 coordinates).  Cubic terms are read from
the action (historical_action.py). The old nullspace calculation is available as cme_couplings().
The overall superpotential couplings y, ybar are free (total_cubic(..., y, ybar)).
Enhanced N=4 supersymmetry imposes additional coupling relations after conventions
are matched. Neither the cubic nor the quartic N=1 master equation fixes them.
See stage22/physical-quantization-and-ghosts.tex for the full-SUSY scope.
Chiral block of flavour f (f = 1, 2, 3) starts at 12 + 8 (f - 1):  phi, psi1, psi2, F, phib, psib1, psib2, Fb.
"""
import sys, os
HERE12 = os.path.dirname(os.path.abspath(__file__))
for sub in ("stage1", "stage2", "stage3", "stage4", "stage6"):
    sys.path.insert(0, os.path.join(HERE12, "..", sub))
from sym import *
from ring import Poly, BASE, from_sym, matrix_at
import sympy as sp
from setup3 import split_data, w1, w2, v1, v2, neg

NFLAV = 3
NFP = 12 + 8 * NFLAV
NP = 2 * NFP
PARF = PAR_F + [0, 1, 1, 0, 0, 1, 1, 0] * NFLAV
PARP = PARF + [1 - p for p in PARF]
CHN = ["phi", "psi1", "psi2", "F", "phib", "psib1", "psib2", "Fb"]
CNAMES = NAMES + [f"{nm}_{f}" for f in range(1, NFLAV + 1) for nm in CHN]
ALLNAMES = CNAMES + [nm + "^+" for nm in CNAMES]
CUBIC = ["f[V,V]", "lamb[V,lam]", "V+[V,c]", "lam+[lam,c]", "lamb+[lamb,c]", "D+[D,c]", "c+cc",
         "lam+ sig xi [V,V]", "D+ xi sig [V,lamb]"]
BLOCKS = [("vector", list(range(12)) + [NFP + I_ for I_ in range(12)])] + \
         [(f"chiral{f}", [12 + 8 * (f - 1) + J for J in range(8)] + [NFP + 12 + 8 * (f - 1) + J for J in range(8)])
          for f in range(1, NFLAV + 1)]
TRIPLES = [t for t in __import__("itertools").permutations(range(1, NFLAV + 1), 3)]
LEVI = {t: (1 if t in [(1, 2, 3), (2, 3, 1), (3, 1, 2)] else -1) for t in TRIPLES}


# ------------------------------------------------------------------ the classical theory
def build(md):
    """free action, cubic structures with unit coefficients, gauge fermion; three flavours"""
    S = md.S
    f_ = md.field
    tr = lambda A: trace(S, A)
    add = S.add
    V = [f_(mu) for mu in range(4)]
    lam, lamb, D, c = [f_(4), f_(5)], [f_(6), f_(7)], f_(8), f_(9)
    S2v, Tv, Tq, Psi = structures(md, NFP)
    sbxi = lambda mu, a: SIGB[mu][a][0]
    xe = [sum((XI[a] * EPS[a][b_] for a in range(2)), gq(0)) for b_ in range(2)]
    M = {}
    for fl in range(1, NFLAV + 1):
        b = 12 + 8 * (fl - 1)
        M[fl] = dict(phi=f_(b), psi=[f_(b + 1), f_(b + 2)], F=f_(b + 3), phib=f_(b + 4), psib=[f_(b + 5), f_(b + 6)], Fb=f_(b + 7),
                     phis=f_(NFP + b), psis=[f_(NFP + b + 1), f_(NFP + b + 2)], Fs=f_(NFP + b + 3),
                     phibs=f_(NFP + b + 4), psibs=[f_(NFP + b + 5), f_(NFP + b + 6)], Fbs=f_(NFP + b + 7))
    S2c = {}
    G = {}
    def acc(name, pol):
        G[name] = add(G.get(name, {}), pol)
    for fl, m in M.items():
        for mu in range(4):
            S2c = add(S2c, tr(m["phib"].d(mu) * m["phi"].d(mu)))
            for a in range(2):
                for b_ in range(2):
                    for cc in range(2):
                        co = II * EPS[a][b_] * SIGB[mu][b_][cc]
                        if co:
                            S2c = add(S2c, tr(co * (m["psib"][a] * m["psi"][cc].d(mu))))
                if sbxi(mu, a):
                    S2c = add(S2c, tr((II * sbxi(mu, a)) * (m["psibs"][a] * m["phib"].d(mu))))
                    for b_ in range(2):
                        if EPS[a][b_]:
                            S2c = add(S2c, tr((-II * sbxi(mu, a) * EPS[a][b_]) * (m["Fbs"] * m["psib"][b_].d(mu))))
        S2c = add(S2c, tr(m["Fb"] * m["F"]))
        S2c = add(S2c, tr(m["phis"] * lin(xe, m["psi"])))
        for a in range(2):
            if XI[a]:
                S2c = add(S2c, tr(XI[a] * (m["psis"][a] * m["F"])))
        for mu in range(4):
            acc("dphib [V,phi]", tr(m["phib"].d(mu) * comm(V[mu], m["phi"])))
            acc("[V,phib] dphi", tr(comm(V[mu], m["phib"]) * m["phi"].d(mu)))
            for a in range(2):
                for b_ in range(2):
                    for cc in range(2):
                        co = II * EPS[a][b_] * SIGB[mu][b_][cc]
                        if co:
                            acc("psib sigb [V,psi]", tr(co * (m["psib"][a] * comm(V[mu], m["psi"][cc]))))
                if sbxi(mu, a):
                    acc("psib+ (sigb xi) [V,phib]", tr(sbxi(mu, a) * (m["psibs"][a] * comm(V[mu], m["phib"]))))
                    for b_ in range(2):
                        if EPS[a][b_]:
                            acc("Fb+ (sigb xi) eps [V,psib]", tr((sbxi(mu, a) * EPS[a][b_]) * (m["Fbs"] * comm(V[mu], m["psib"][b_]))))
        acc("phi+ [phi,c]", tr(m["phis"] * comm(m["phi"], c)))
        acc("psi+ [psi,c]", add(*[tr(m["psis"][a] * comm(m["psi"][a], c)) for a in range(2)]))
        acc("F+ [F,c]", tr(m["Fs"] * comm(m["F"], c)))
        acc("phib+ [phib,c]", tr(m["phibs"] * comm(m["phib"], c)))
        acc("psib+ [psib,c]", add(*[tr(m["psibs"][a] * comm(m["psib"][a], c)) for a in range(2)]))
        acc("Fb+ [Fb,c]", tr(m["Fbs"] * comm(m["Fb"], c)))
        acc("Fb+ [xi lam, phib]", tr(m["Fbs"] * comm(lin(xe, lam), m["phib"])))
        for a in range(2):
            for b_ in range(2):
                if EPS[a][b_]:
                    acc("phib [lam,psi]", tr(EPS[a][b_] * (m["phib"] * comm(lam[a], m["psi"][b_]))))
                    acc("phi [lamb,psib]", tr(EPS[a][b_] * (m["phi"] * comm(lamb[a], m["psib"][b_]))))
        acc("D [phib,phi]", tr(D * comm(m["phib"], m["phi"])))
    # superpotential candidates: one structure per ordered triple of distinct flavours
    U = {}
    for (a1, b1, c1) in TRIPLES:
        U[f"W: F{a1} phi{b1} phi{c1}"] = tr(M[a1]["F"] * (M[b1]["phi"] * M[c1]["phi"]))
        U[f"Wb: Fb{a1} phib{b1} phib{c1}"] = tr(M[a1]["Fb"] * (M[b1]["phib"] * M[c1]["phib"]))
        y, yb = {}, {}
        for a in range(2):
            for b_ in range(2):
                if EPS[a][b_]:
                    y = add(y, tr(EPS[a][b_] * (M[a1]["phi"] * (M[b1]["psi"][a] * M[c1]["psi"][b_]))))
                    yb = add(yb, tr(EPS[a][b_] * (M[a1]["phib"] * (M[b1]["psib"][a] * M[c1]["psib"][b_]))))
        U[f"W: phi{a1} psi{b1} psi{c1}"] = y
        U[f"Wb: phib{a1} psib{b1} psib{c1}"] = yb
    return dict(S2=add(S2v, S2c), Tv=Tv, Tq=Tq, Psi=Psi, G=G, U=U)


def _match(basis, names, target):
    """the combination of nullspace vectors whose components on the names in target equal target (exact)"""
    keys = list(target)
    cols = [[vec[names.index(k)] for vec in basis] for k in keys]
    n = len(basis)
    # Gauss-Jordan on the augmented system  cols . s = target
    rows = [list(cols[i]) + [gq(target[keys[i]])] for i in range(len(keys))]
    piv, r = [], 0
    for col in range(n):
        pr = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = gq(1) / rows[r][col]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                fac = rows[i][col]
                rows[i] = [x - fac * yv for x, yv in zip(rows[i], rows[r])]
        piv.append(col)
        r += 1
    assert all(not row[n] for row in rows[r:]), "target F-terms not reachable"
    sol = [gq(0)] * n
    for i, pc in enumerate(piv):
        sol[pc] = rows[i][n]
    return [sum((sol[k] * basis[k][j] for k in range(n)), gq(0)) for j in range(len(names))]


def solve_couplings():
    """Historical API: read action coefficients, then test the cubic identity."""
    from historical_action import coefficients
    cp = coefficients(3)
    P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    Lm = tuple(a + b for a, b in zip(P, K))
    col3 = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
    md = Modes(col3, NP, PARP, NFP); S = md.S
    dat = build(md)
    S2 = dat["S2"]
    S3 = total_cubic(S, dat, cp, Fr(2, 3), Fr(5, 7))
    return cp, not bracket(S, S2, S3)


def cme_couplings():
    """all cubic coefficients from the master equation, on a numeric colour-ordered mode set"""
    P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
    Lm = tuple(a + b for a, b in zip(P, K))
    col3 = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
    md = Modes(col3, NP, PARP, NFP); S = md.S
    dat = build(md)
    S2 = dat["S2"]
    xv = nullspace([bracket(S, S2, dat["Tv"][k]) for k in CUBIC])
    assert len(xv) == 1
    nv = gq(Fr(1, 2)) / xv[0][0]
    cv = {k: v * nv for k, v in zip(CUBIC, xv[0])}
    gn = list(dat["G"])
    xg = nullspace([bracket(S, S2, dat["G"][k]) for k in gn])
    assert len(xg) == 1
    ng = gq(1) / xg[0][gn.index("psib sigb [V,psi]")]
    cg = {k: v * ng for k, v in zip(gn, xg[0])}
    info = {}
    cps = {}
    for tag, key, letter in (("chiral", "W: ", "F"), ("antichiral", "Wb: ", "Fb")):
        names = [k for k in dat["U"] if k.startswith(key)]
        xb = nullspace([bracket(S, S2, dat["U"][k]) for k in names])
        info[tag + " nullspace dimension"] = len(xb)
        sc = "phib" if letter == "Fb" else "phi"
        target = {f"{key}{letter}{a} {sc}{b} {sc}{c_}": LEVI[(a, b, c_)] for (a, b, c_) in TRIPLES}
        sol = _match(xb, names, target)
        cps[tag] = {k: v for k, v in zip(names, sol) if v}
    S3 = total_cubic(S, dat, dict(gauge=cv, matter=cg, **cps), Fr(2, 3), Fr(5, 7))
    ok = not bracket(S, S2, S3)
    cme_couplings.info = info
    return dict(gauge=cv, matter=cg, **cps), ok


def total_cubic(S, dat, cp, g_chiral, g_antichiral):
    parts = [S.scale(v, dat["Tv"][k]) for k, v in cp["gauge"].items()]
    parts += [S.scale(v, dat["G"][k]) for k, v in cp["matter"].items()]
    if g_chiral:
        parts += [S.scale(v * g_chiral, dat["U"][k]) for k, v in cp["chiral"].items()]
    if g_antichiral:
        parts += [S.scale(v * g_antichiral, dat["U"][k]) for k, v in cp["antichiral"].items()]
    return S.add(*parts)


# ------------------------------------------------------------------ symbolic momentum modes
PV = [[Poly.var(4 * blk + i) for i in range(4)] for blk in range(3)]      # q, b, c as Poly 4-tuples
SV = [[BASE[4 * blk + i] for i in range(4)] for blk in range(3)]           # the same as sympy symbols
HALF = Fr(1, 2)


def external(blk, holomorphic):
    """external momentum of block blk (1 or 2): general, or on the cone w = 0 with v = (x_0, x_1)"""
    if not holomorphic:
        return tuple(PV[blk]), list(SV[blk])
    x0, x1 = PV[blk][0], PV[blk][1]
    s0, s1 = SV[blk][0], SV[blk][1]
    pP = (x1 * gq(-HALF), x1 * (II * gq(-HALF)), x0 * gq(-HALF), x0 * (II * gq(HALF)))
    pS = [-s1 / 2, -sp.I * s1 / 2, -s0 / 2, sp.I * s0 / 2]
    return pP, pS


def wv_subs(ks):
    q1, q2, q3, q4 = ks
    return {w1: -q3 + sp.I * q4, w2: -(q1 + sp.I * q2), v1: -(q3 + sp.I * q4), v2: -(q1 - sp.I * q2)}


class SymModes:
    """momentum modes with symbolic momenta, labelled by strings; interface of color.Modes"""
    LABELS = ["k1", "k2", "k3", "p1", "p2", "p0"]

    def __init__(self, holomorphic):
        q, qS = tuple(PV[0]), list(SV[0])
        p1, p1S = external(1, holomorphic)
        p2, p2S = external(2, holomorphic)
        sub = lambda a, b: tuple(x - y for x, y in zip(a, b))
        momP = {"k1": q, "k2": sub(q, p1), "k3": sub(sub(q, p1), p2), "p1": p1, "p2": p2,
                "p0": tuple(-(x + y) for x, y in zip(p1, p2))}
        momS = {"k1": qS, "k2": [a - b for a, b in zip(qS, p1S)], "k3": [a - b - c_ for a, b, c_ in zip(qS, p1S, p2S)],
                "p1": p1S, "p2": p2S, "p0": [-(a + b) for a, b in zip(p1S, p2S)]}
        col = {"k1": (1, 0), "k2": (2, 0), "k3": (3, 0), "p1": (1, 2), "p2": (2, 3), "p0": (3, 1)}
        self.modes = list(self.LABELS) + ["-" + l for l in self.LABELS]
        self.idx = {m: k for k, m in enumerate(self.modes)}
        self.mom, self.momS, self.colour, self.negof = {}, {}, {}, {}
        for l in self.LABELS:
            self.mom[l], self.momS[l], self.colour[l] = momP[l], momS[l], col[l]
            self.mom["-" + l] = tuple(-x for x in momP[l]); self.momS["-" + l] = [-x for x in momS[l]]
            self.colour["-" + l] = (col[l][1], col[l][0])
            self.negof[l], self.negof["-" + l] = "-" + l, l
        self.n, self.nf, self.fpar = NP, NFP, PARP
        pairs = [(self.idx[m] * NP + A, self.idx[self.negof[m]] * NP + NFP + A) for m in self.modes for A in range(NFP)]
        self.S = Space(PARP * len(self.modes), pairs)
        self.active = list(self.modes)

    def gen(self, A, m):
        return self.idx[m] * self.n + A

    def field(self, A):
        return CF([(gq(1), (self.gen(A, m),), self.colour[m], self.mom[m]) for m in self.active], self.fpar[A])

    def mode_of(self, g):
        return self.modes[g // self.n]

    def vertex(self, triple, cp, g_chiral, g_antichiral):
        """the gauge-fixed cubic interaction with one leg on each mode of the triple"""
        self.active = list(triple) + [self.negof[m] for m in triple]
        dat = build(self)
        S3 = total_cubic(self.S, dat, cp, g_chiral, g_antichiral)
        S3g = gauge_fix(self.S, S3, dat["Psi"])
        want = sorted(self.idx[m] for m in triple)
        self.active = list(self.modes)
        return {mono: cf for mono, cf in S3g.items() if sorted(g // self.n for g in mono) == want}

    def lifted(self, dsplit, key, modes):
        """column-wise operator from the stage-1 matrices dsplit[model][key] on the given modes"""
        T, zero = {}, set()
        for m in modes:
            base = self.idx[m] * self.n
            for name, idxs in BLOCKS:
                cols = matrix_at(dsplit[name][key], wv_subs(self.momS[m]))
                for j in range(len(idxs)):
                    col = cols.get(j)
                    if col:
                        T[base + idxs[j]] = {base + idxs[i]: cf for i, cf in col.items()}
                    else:
                        zero.add(base + idxs[j])
        return T, zero

    def rectangular(self, dsplit, key, m):
        """a matrix from or to the minimal basis: {(model, row or column index): ...} at the mode m"""
        return {name: matrix_at(dsplit[name][key], wv_subs(self.momS[m])) for name, _ in BLOCKS}


# ------------------------------------------------------------------ contractions
def edge_space(md, e):
    modes = {md.idx["k%d" % e], md.idx["-k%d" % e]}
    return Space(md.S.par, [(f, a) for f, a in md.S.pairs if f // md.n in modes])


def cross_bracket(S, Se, F, G):
    """D0_e(F G) when F and G carry one leg each on the edge:  (-1)^F {F, G}_e"""
    if not F or not G:
        return {}
    return S.scale(-1 if S.parity(F) else 1, bracket(Se, F, G))


def cross_propagator(S, Se, DG, F, G):
    """d_P(F G) for d_P = -(1/2)[d_G, D0]_+ when F and G carry one leg each on the edge"""
    if not F or not G:
        return {}
    eF = -1 if S.parity(F) else 1
    a = bracket(Se, DG(F), G)
    b = bracket(Se, F, DG(G))
    return S.add(S.scale(Fr(eF, 2), a), S.scale(Fr(-1, 2), b))


def self_propagator(S, Se, DG, p):
    D0 = Se.laplacian(1)
    return S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))


def to_poly(p):
    """uniform polynomial coefficients"""
    return {m: (c if isinstance(c, Poly) else Poly.const(c)) for m, c in p.items() if c}

