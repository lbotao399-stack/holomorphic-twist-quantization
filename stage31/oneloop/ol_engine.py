#!/usr/bin/env python3
"""Stage 31 (one loop): shared engine for the loop-by-loop workflow in the standard gauge G_0.

Built on the Stage 23/24 exact machinery (manuscript component action, Q(i,sqrt2)[q,b,c,g,y,ybar] coefficients,
gl(2) double-line colour, adjoint chiral multiplet with W = y tr(phi^3)/3, Wbar = ybar tr(phibar^3)/3):

  * GenModes: momentum modes given as integer combinations of the loop momentum q and external momenta b, c;
  * vertices by sector (pure_gauge, gauge_matter, W, Wbar) and the quartic vertices omitted by Stage 23
    (-g^2/4 tr[V,V]^2 and -g^2 tr([V,phibar][V,phi])), with a quartic CME check;
  * exact proper-time integrals for an E-gon (E = 1, 2, 3):
      cut ("marked") edge exp(-eps k^2) - 1, other edges int_eps^L: finite (L-independent) part and 1/eps part;
      unmarked (all edges int_eps^L): coefficient of log(L/eps) and of 1/eps;
  * the tensor-trick homotopy K = sum_i Pi_{m_1}..Pi_{m_{i-1}} h_{m_i} for multilinear functionals (one generator
    per external mode), with M K + K M = 1 - Pi_{m_1}..Pi_{m_k}: a closed functional O is M-exact iff
    Pi..Pi O = 0, and then O = M(K O) with K O local (h constant, Pi polynomial).
Units of every integrated value: 1/(16 pi^2).  Logarithms: log2 (bubble, E=2), log3_2 (triangle, E=3).
"""
from pathlib import Path
import itertools, json, sys
from math import factorial

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "stage24"))
sys.path.insert(0, str(ROOT / "stage23"))
import q1_pairs as QP                      # noqa: E402  (16-slot ring, manuscript action, DATA incl. GS)
import oneloop_int as OI                   # noqa: E402

MK, MC = QP.MK, QP.MC
Exact = QP.Exact
DATA = QP.DATA
Poly = MK.Poly
BASE = MK.BASE                              # q0..3, b0..3, c0..3, g, y, ybar, unused
QSYM, BSYM, CSYM = BASE[0:4], BASE[4:8], BASE[8:12]
GSYM, YSYM, YBSYM = BASE[12], BASE[13], BASE[14]
HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
NP, NF = MC.NP, MC.NF
NAMES = MC.NAMES
SECTORS_ALL = ("pure_gauge", "gauge_matter", "W", "Wbar")
LOGSYM = {1: sp.Symbol("log2"), 2: sp.Symbol("log3_2")}


# ----------------------------------------------------------------------------------------------------------------
# modes
# ----------------------------------------------------------------------------------------------------------------
class GenModes(MC.Modes):
    """positive modes name -> (a, b, c): momentum a q + b p_b + c p_c (vectors), plus their negatives"""

    def __init__(self, moms, colours=None):
        positive = list(moms)
        self.modes = positive + ["-" + m for m in positive]
        self.idx = {m: i for i, m in enumerate(self.modes)}
        qv, bv, cv = [tuple(Poly.var(4 * j + i) for i in range(4)) for j in range(3)]
        self.mom, self.momS, self.coef = {}, {}, {}
        for m, (a, b, c) in moms.items():
            self.coef[m] = (a, b, c)
            self.mom[m] = tuple(qv[i] * a + bv[i] * b + cv[i] * c for i in range(4))
            self.momS[m] = tuple(a * QSYM[i] + b * BSYM[i] + c * CSYM[i] for i in range(4))
        self.colour = {m: (0, 0) for m in positive}
        if colours:
            self.colour.update(colours)
        self.negof = {}
        for m in positive:
            self.coef["-" + m] = tuple(-x for x in self.coef[m])
            self.mom["-" + m] = tuple(-x for x in self.mom[m])
            self.momS["-" + m] = tuple(-x for x in self.momS[m])
            self.colour["-" + m] = self.colour[m][::-1]
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * NP + f, self.idx[self.negof[m]] * NP + NF + f)
                 for m in self.modes for f in range(NF)]
        self.eta = len(self.modes) * NP
        self.S = MC.Space(MC.PARITY * len(self.modes) + [1], pairs)
        self.active = list(self.modes)

    def set_colour(self, m, col):
        self.colour[m] = tuple(col)
        self.colour[self.negof[m]] = tuple(col)[::-1]

    def field(self, index):
        return MC.CF([(Exact.const(1), (self.idx[m] * NP + index,), self.colour[m], self.mom[m])
                      for m in self.active], MC.PARITY[index])

    def describe(self, monomial):
        return ["eta" if g == self.eta else NAMES[g % NP] + "(" + self.modes[g // NP] + ")" for g in monomial]

    def gen(self, name, mode):
        return self.idx[mode] * NP + NAMES.index(name)

    def mode_of(self, g):
        return self.modes[g // NP]


def vertex(md, triple, sectors=SECTORS_ALL):
    md.active = list(triple) + [md.negof[m] for m in triple]
    V = MC.vertices(md, triple)
    md.active = list(md.modes)
    out = {}
    for key in sectors:
        out = md.S.add(out, V[key])
    return out


def quartic(md, modes4, sectors=SECTORS_ALL):
    """-g^2/4 tr([V_mu,V_nu][V_mu,V_nu]) (pure_gauge) and -g^2 tr([V_mu,phibar][V_mu,phi]) (gauge_matter),
    restricted to the four given modes (each once)"""
    S = md.S
    md.active = list(dict.fromkeys(list(modes4) + [md.negof[m] for m in modes4]))
    f = md.field
    V = [f(mu) for mu in range(4)]
    phi, phib = f(12), f(16)
    tr = lambda x: MC.trace(S, x)
    out = {}
    g2 = MC.GAUGE * MC.GAUGE
    if "pure_gauge" in sectors:
        for mu in range(4):
            for nu in range(4):
                cm = MC.comm(V[mu], V[nu])
                out = S.add(out, tr((Exact.const(sp.Rational(-1, 4)) * g2) * (cm * cm)))
    if "gauge_matter" in sectors:
        for mu in range(4):
            out = S.add(out, tr((Exact.const(-1) * g2) * (MC.comm(V[mu], phib) * MC.comm(V[mu], phi))))
    md.active = list(md.modes)
    wanted = sorted(md.idx[m] for m in modes4)
    return {mono: c for mono, c in out.items() if sorted(g // NP for g in mono) == wanted}


def free_derivation(md, modes, key="M"):
    return md.S.derivation(md.lifted(DATA, key, list(modes))[0], 1)


def edge_space(md, modes):
    sel = {md.idx[m] for m in modes}
    return MC.Space(md.S.par, [(f, a) for f, a in md.S.pairs if f // NP in sel])


def gf_derivation(md, e, key="G0"):
    """gauge-fixing operator on the line of mode e (both orientations)"""
    return md.S.derivation(md.lifted(DATA, key, [e, md.negof[e]])[0], 1)


def propagate(md, e, key, poly):
    """d_P on the line of mode e in the ARTICLE convention, = - (Stage 23 physical_propagator with G = DATA[.][key]).

    Sign fixed by three exact engine facts (check_conventions.py): the CME reads M S + (1/2){S,S} = 0 with the
    physical bracket {,} = MC.physical_heat (check_quartic_cme.py); Delta_phys(FG) contains +(-1)^|F| {F,G}; and
    [M, physical_propagator] = + q^2 Delta_phys.  The BV-RG identity (Q - hbar Delta_L) e^{hbar d_P} =
    e^{hbar d_P}(Q - hbar Delta_eps), which is what makes the CME the classical limit of the QME for e^{-S/hbar},
    requires [Q, d_P] = -(Delta_eps - Delta_L); hence d_P = -physical_propagator.  Graphs with an even number of
    propagators (Stage 24 cut triangles) are unaffected."""
    return md.S.scale(-1, MC.physical_propagator(md, edge_space(md, [e, md.negof[e]]), gf_derivation(md, e, key), poly))


def cut(md, e, left, right):
    """physical antibracket {left, right} restricted to the line of mode e (identity kernel)"""
    return MC.physical_heat(md, edge_space(md, [e, md.negof[e]]), left, right)


def laplacian_cut(md, e, poly):
    """-Delta on the line of mode e (identity kernel), the Stage 23/24 convention for a cut between two vertices"""
    return md.S.scale(-1, edge_space(md, [e, md.negof[e]]).laplacian(1)(poly))


def keep_external(md, poly, external):
    ext = {md.idx[m] for m in external} | {None}
    return {m: c for m, c in poly.items() if c and all((g // NP if g != md.eta else None) in ext for g in m)}


# ----------------------------------------------------------------------------------------------------------------
# proper-time integrals
# ----------------------------------------------------------------------------------------------------------------
def _dirichlet(exps):
    """int over the standard simplex of prod a_e^{i_e} (measure da_1..da_{E-1})"""
    num = 1
    for e in exps:
        num *= factorial(e)
    return sp.Rational(num, factorial(sum(exps) + len(exps) - 1))


def unmarked_parts(alpha, shifts):
    """(coefficient of log(L/eps), coefficient of 1/eps, coefficient of 1/eps^2) for an E-gon, all edges int_eps^L"""
    E = len(shifts)
    res = []
    for shift, kind in ((2 - E, "log"), (1 - E, "div"), (-E, "div2")):
        expr, tau = OI.integrand(alpha, shifts, shift)
        val = sp.Integer(0)
        if expr != 0:
            gens = list(tau[1:]) + [OI.U]
            for mon, cf in sp.Poly(expr, *gens).terms():
                exps = (0,) + tuple(mon[:-1])
                m = mon[-1]
                if kind == "log":
                    assert sum(exps) - m == -E, ("log homogeneity", exps, m)
                    val += cf * _dirichlet(exps)
                else:
                    want = -E - 1 if kind == "div" else -E - 2
                    assert sum(exps) - m == want, ("div homogeneity", exps, m)
                    v, lg = OI.F_param(0, exps, m)
                    assert lg == 0
                    if kind == "div2":
                        v = v * sp.Rational(1, 1)       # int_{[1,oo)^E} in units eps = 1 -> eps^{-2} coefficient
                    val += cf * v
        res.append(sp.expand(val))
    return tuple(res)


class Integrator:
    """exact integrals of engine coefficients for an E-gon with symbolic shifts (lists of sympy 4-vectors)"""

    def __init__(self, shifts):
        self.shifts = [list(s) for s in shifts]
        self.E = len(shifts)
        self.cache_cut, self.cache_cutdiv, self.cache_un = {}, {}, {}

    def _cut(self, alpha):
        if alpha not in self.cache_cut:
            self.cache_cut[alpha] = OI.local_parts(alpha, self.shifts)
            self.cache_cutdiv[alpha] = OI.local_parts(alpha, self.shifts, divergent=True)
        return self.cache_cut[alpha], self.cache_cutdiv[alpha]

    def _un(self, alpha):
        if alpha not in self.cache_un:
            self.cache_un[alpha] = unmarked_parts(alpha, self.shifts)
        return self.cache_un[alpha]

    @staticmethod
    def _apply(coefficient, fn):
        """sum over q-monomials of (rest of the coefficient) * fn(alpha) (fn returns sympy); returns sympy expr"""
        total = sp.Integer(0)
        for part, factor in ((coefficient.a, 1), (coefficient.b, sp.sqrt(2))):
            for exponent, number in part.t.items():
                alpha = tuple(exponent[:4])
                val = fn(alpha)
                if val == 0:
                    continue
                rest = sp.Rational(number.re.numerator, number.re.denominator) + \
                    sp.I * sp.Rational(number.im.numerator, number.im.denominator)
                for v, k in zip(BASE[4:], exponent[4:]):
                    rest *= v ** k
                total += factor * rest * val
        return sp.expand(total)

    def cut_fin(self, coefficient, c):
        return self._apply(coefficient, lambda a: self._cut(a)[0][c])

    def cut_div(self, coefficient, c):
        return self._apply(coefficient, lambda a: self._cut(a)[1][c])

    def un_log(self, coefficient):
        return self._apply(coefficient, lambda a: self._un(a)[0])

    def un_div(self, coefficient):
        return self._apply(coefficient, lambda a: self._un(a)[1])

    def un_div2(self, coefficient):
        return self._apply(coefficient, lambda a: self._un(a)[2])


def split_log(expr, E):
    """sympy expr -> (Exact rational part, Exact coefficient of LOG[E-1])"""
    if E < 2:
        return Exact.const(expr), Exact()
    L = OI.LOG[E - 1]
    expr = sp.expand(expr)
    lc = sp.expand(expr.coeff(L))
    rat = sp.expand(expr - lc * L)
    assert L not in rat.free_symbols
    return Exact.const(rat), Exact.const(lc)


def integrate_poly(S, poly, fn):
    """apply fn(coefficient) -> sympy to every monomial; returns {mono: sympy}"""
    out = {}
    for mono, c in poly.items():
        v = fn(c)
        if v != 0:
            out[mono] = sp.expand(out.get(mono, 0) + v)
    return {m: v for m, v in out.items() if v != 0}


def to_exact(d):
    return {m: Exact.const(v) for m, v in d.items() if v != 0}


# ----------------------------------------------------------------------------------------------------------------
# homotopy, projection, reflection
# ----------------------------------------------------------------------------------------------------------------
def pi_automorphism(md, modes, key="Pi"):
    """even automorphism applying the matrix DATA[.][key] (Pi) to the generators of the given modes"""
    S = md.S
    image = {g: {g: Exact.const(1)} for g in range(S.n)}
    cols, zeros = md.lifted(DATA, key, list(modes))
    image.update(cols)
    image.update({g: {} for g in zeros})
    return S.automorphism(image)


def homotopy_K(md, modes):
    """K = sum_i Pi_{<i} h_i on functionals with exactly one generator at each of the given ordered modes"""
    S = md.S
    hs = [S.derivation(md.lifted(DATA, "h", [m])[0], 1) for m in modes]
    pis = [pi_automorphism(md, [m]) for m in modes]

    def K(poly):
        out = {}
        for i in range(len(modes)):
            t = hs[i](poly)
            for j in range(i):
                t = pis[j](t)
            out = S.add(out, t)
        return out
    return K


def project_all(md, modes):
    A = pi_automorphism(md, modes)
    return A


def substitute(md, poly, mapping, momsub):
    """relabel generators by mode (mapping: old mode -> new mode) and substitute momentum symbols in coefficients"""
    S = md.S
    out = {}
    for mono, c in poly.items():
        gens = [md.idx[mapping[md.mode_of(g)]] * NP + g % NP if g != md.eta else g for g in mono]
        coeff = Exact.const(sp.expand(c.sym().subs(momsub, simultaneous=True)))
        acc = {(): Exact.const(1)}
        for g in gens:
            acc = S.mul(acc, {(g,): Exact.const(1)})
            if not acc:
                break
        out = S.add(out, S.scale(coeff, acc))
    return out


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": str(c.sym() if hasattr(c, "sym") else c)}
            for m, c in poly.items() if c]


def show_sym(md, d):
    return [{"fields": md.describe(m), "coefficient": str(v)} for m, v in d.items() if v != 0]


def ghost_degree(md, mono):
    """ordinary ghost number of a monomial (c:+1, cprime:-1, antifields -1-gh); xi carries none"""
    gh = [0] * NF
    gh[9], gh[10] = 1, -1
    tot = 0
    for g in mono:
        if g == md.eta:
            continue
        f = g % NP
        tot += gh[f] if f < NF else -1 - gh[f - NF]
    return tot


def momentum_degree(c):
    """set of total degrees in the momentum variables of an Exact coefficient"""
    degs = set()
    for part in (c.a, c.b):
        for e in part.t:
            degs.add(sum(e[:12]))
    return degs


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1, default=str) + "\n")
