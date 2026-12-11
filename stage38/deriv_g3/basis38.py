#!/usr/bin/env python3
"""Stage 38 / deriv_g3: candidate structures in ENGINE units (lib36 dictionary; ops36 operator algebra).

Engine output = s_1((d^I frak f_A)(d^J frak f_B)) = -1/4 s_1((d^I fhat_A)(d^J fhat_B)) in units 1/(16 pi^2), g = 1,
C <-> F, C_2 <-> -6.  Spinor contraction X_a Y^a = sum eps^{ab} X_a Y_b, eps^{01} = +1 (ops36.EPS).
Patterns: 'A' = d_{+b} on f_A (at x'),  'B' = d_{+b} on f_B (at x''),  '0' = no derivative.

(a) one-site:   S(X) = -3 E_X - 3/4 [V_{+a}, lbar^a]_X  is the engine form of -1/4 s_1(fhat_X) (s07:eq:s1f with its
    g^3 residual);  one-site = d(S(A)) f_B + d(f_A) S(B)  (d on the differentiated letter).
(b) lift:  thm:alld (s08:eq:alld, line 3) with the derivative split by s08:eq:pattern/s08:eq:weight, then
    s08:eq:lift:  d d f -> nabla_(b nabla_a) f,  d_a c -> -2 lbar_a,  d_b d_a c -> -2 nabla_(b lbar_a).
    Article/(g^2/8pi^2) = -c4(E,G) (d_a f_E)(x1)(d^a c^G)(x2) + c4(E,G) (d_a c^E)(x1)(d^a f_G)(x2),
    c4(x,y) = C_{Axu} C^u_{By};  engine = -1/2 * article/(g^2/8pi^2).
(c) E-terms: E = nabla_{+a} lbar^a (lambda_- field equation); eight two-site E-structures e1..e4 x {c4, c5}.
(d) chain-coloured V lbar f with one d_+ (derivative analogues of Wch), nine Lorentz contractions L1..L9.
(e) lbar_b f f with every open-colour tensor built from structure constants (6 chains + 10 delta.C).
"""
import itertools
import lib38 as T

O = T.O
EPS = O.EPS
fresh = O.fresh


# ------------------------------------------------------------------------------------------------ colour tensors
def c4(x, y):
    u = fresh()
    return [("F", "A", x, u), ("F", u, "B", y)]


def c5(x, y):
    return c4(y, x)


def dd(x, y):
    return [("d", "A", x), ("d", "B", y)]


def chain(p, q, m):
    """[p|m|q] := F_{A p u} F_{m u v} F_{B q v}   (stage36 ana_open3.chain(p, q, m))"""
    u, v = fresh(), fresh()
    return [("F", "A", p, u), ("F", "B", q, v), ("F", m, u, v)]


PERMS = ["xyz", "xzy", "yxz", "yzx", "zxy", "zyx"]


def chain_col(perm):
    """perm = (p, q, m) as letters of the three factor labels x, y, z (stage36 naming Wch[perm])"""
    def f(x, y, z):
        lab = dict(x=x, y=y, z=z)
        return chain(lab[perm[0]], lab[perm[1]], lab[perm[2]])
    return f


def deltaC_cols():
    """the ten delta.F tensors over (A, B, x, y, z)"""
    names = ["A", "B", "x", "y", "z"]
    out = []
    for i, j in itertools.combinations(range(5), 2):
        rest = [n for k, n in enumerate(names) if k not in (i, j)]
        pair = (names[i], names[j])

        def f(x, y, z, pair=pair, rest=rest):
            lab = dict(A="A", B="B", x=x, y=y, z=z)
            return [("d", lab[pair[0]], lab[pair[1]]), ("F",) + tuple(lab[r] for r in rest)]
        out.append((f"d{pair[0]}{pair[1]}F{''.join(rest)}", f))
    return out


# ------------------------------------------------------------------------------------------------ letters
def f():
    return O.fN()


def lb(a):
    return O.lbN(a)


def E():
    return O.Elam()


def nab(op, a):
    return O.nabla(op, "+", a)


def DDf(b, a):
    """nabla_(b nabla_a) f"""
    return O.scale(O.add(nab(nab(f(), a), b), nab(nab(f(), b), a)), 0.5)


def Slb(b, a):
    """nabla_(b lbar_a)"""
    return O.scale(O.add(nab(lb(a), b), nab(lb(b), a)), 0.5)


def epair(Xa, Yb, col):
    return O.eps_pair(Xa, Yb, col)


def etriple(Xa, Yb, Z, col):
    """sum eps^{ab} X_a Y_b Z  with colour col(x, y, z) over (X, Y, Z)"""
    def fn(_lab=None):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in O.triple(Xa(a), Yb(b), Z, col)()]
        return out
    return fn


# ------------------------------------------------------------------------------------------------ (a) one-site
def Vlb():
    def fn(lab):
        out = []
        for (a, b), e in EPS.items():
            out += [(e * k, c, fs) for (k, c, fs) in O.bracket(O.Vp(a), O.lbN(b))(lab)]
        return out
    return fn


def S1():
    return O.add(O.scale(E(), -3), O.scale(Vlb(), -0.75))


def one_site(pat, b):
    if pat == "A":
        return O.add(O.pair(O.d(S1(), "+", b), f(), dd), O.pair(O.d(f(), "+", b), S1(), dd))
    if pat == "B":
        return O.add(O.pair(S1(), O.d(f(), "+", b), dd), O.pair(f(), O.d(S1(), "+", b), dd))
    return O.add(O.pair(S1(), f(), dd), O.pair(f(), S1(), dd))


# ------------------------------------------------------------------------------------------------ (b) lift
def lift_pieces(pat, b):
    """the four pieces of -1/2 * [article/(g^2/8pi^2)] after the lift, with their weights (engine units)"""
    w1, w2 = {"A": (1 / 3, 1 / 6), "B": (1 / 6, 1 / 3)}[pat]
    P1 = O.scale(epair(lambda a: DDf(b, a), lambda c: lb(c), c4), -w1)          # -1/2 *  2 w1 (DDf)_{ba} lbar^a
    P2 = O.scale(epair(lambda a: nab(f(), a), lambda c: Slb(b, c), c4), -w2)    # -1/2 *  2 w2 (nabla_a f) S_b^a
    P3 = O.scale(epair(lambda a: Slb(b, a), lambda c: nab(f(), c), c4), w1)     # -1/2 * -2 w1 S_{ba} nabla^a f
    P4 = O.scale(epair(lambda a: lb(a), lambda c: DDf(b, c), c4), w2)           # -1/2 * -2 w2 lbar_a (DDf)_b^a
    return [("lift_DDf.lb", P1), ("lift_Df.Slb", P2), ("lift_Slb.Df", P3), ("lift_lb.DDf", P4)]


def lift0():
    """m = n = 0: -1/2 c4 (nabla_a f) lbar^a + 1/2 c4 lbar_a nabla^a f"""
    return O.add(O.scale(epair(lambda a: nab(f(), a), lambda c: lb(c), c4), -0.5),
                 O.scale(epair(lambda a: lb(a), lambda c: nab(f(), c), c4), 0.5))


def lift(pat, b):
    return O.add(*[p for _, p in lift_pieces(pat, b)])


# ------------------------------------------------------------------------------------------------ (c) E-terms
def E_terms(b):
    out = []
    for cn, col in [("c4", c4), ("c5", c5)]:
        out.append((f"e1[{cn}] (nab_b f)E", O.pair(nab(f(), b), E(), col)))
        out.append((f"e2[{cn}] f(nab_b E)", O.pair(f(), nab(E(), b), col)))
        out.append((f"e3[{cn}] V_a nab^a nab_b E", epair(lambda a: O.Vp(a), lambda c: nab(nab(E(), b), c), col)))
        out.append((f"e4[{cn}] (d_b V_a) nab^a E", epair(lambda a: O.d(O.Vp(a), "+", b), lambda c: nab(E(), c), col)))
    return out


# ------------------------------------------------------------------------------------------------ (d) Wch analogues
def tri_sum(fn, col):
    """sum_{a,c} eps^{ac} X Y Z with (X, Y, Z) = fn(a, c), colour col(x, y, z) over the factor order (X, Y, Z)"""
    def op(_lab=None):
        out = []
        for (a, c), e in EPS.items():
            X, Y, Z = fn(a, c)
            out += [(e * k, cc, fs) for (k, cc, fs) in O.triple(X, Y, Z, col)()]
        return out
    return op


def wch_lorentz(b):
    """nine Lorentz structures V lbar f with one d_+ and free index b; factor order (V, lbar, f) = (x, y, z)"""
    V, d = O.Vp, O.d
    return [
        ("L1 (d_b V_a) lb^a f", lambda a, c: (d(V(a), "+", b), lb(c), f())),
        ("L2 (d_a V_b) lb^a f", lambda a, c: (d(V(b), "+", a), lb(c), f())),
        ("L3 (d_a V^a) lb_b f [curl]", lambda a, c: (d(V(c), "+", a), lb(b), f())),
        ("L4 V_a (d_b lb^a) f", lambda a, c: (V(a), d(lb(c), "+", b), f())),
        ("L5 V_b (d_a lb^a) f [E]", lambda a, c: (V(b), d(lb(c), "+", a), f())),
        ("L6 V_a (d^a lb_b) f", lambda a, c: (V(a), d(lb(b), "+", c), f())),
        ("L7 V_a lb^a (d_b f)", lambda a, c: (V(a), lb(c), d(f(), "+", b))),
        ("L8 V_b lb_a (d^a f)", lambda a, c: (V(b), lb(a), d(f(), "+", c))),
        ("L9 V_a lb_b (d^a f)", lambda a, c: (V(a), lb(b), d(f(), "+", c))),
    ]


def wch_basis(b, which="all"):
    """chain-coloured Wch analogues.  which='nat': L1, L4, L7 = d_{+b} acting on V, lbar, f in V_{+a} lbar^a f;
    which='all': L1..L9 (every contraction);  which='noncurl': V enters bare or as the
    symmetric d_(b V_a) only (L1+L2, L4..L9), i.e. the curl d_a V^a (= f at this order) is excluded."""
    out = []
    lor = wch_lorentz(b)
    for perm in PERMS:
        col = chain_col(perm)
        if which == "nat":
            # d_{+b} distributed over the three factors of Wch = V_{+a} lbar^a f (free index on the derivative)
            for k in (0, 3, 6):
                out.append((f"Wch'[{perm}] {lor[k][0]}", tri_sum(lor[k][1], col)))
        elif which == "all":
            for name, fn in lor:
                out.append((f"Wch'[{perm}] {name}", tri_sum(fn, col)))
        else:
            out.append((f"Wch'[{perm}] L1+L2 (d_(b V_a)) lb^a f", O.add(tri_sum(lor[0][1], col), tri_sum(lor[1][1], col))))
            for name, fn in lor[3:]:
                out.append((f"Wch'[{perm}] {name}", tri_sum(fn, col)))
    return out


def wch0(perm):
    """m = n = 0 Wch[perm] = V_{+a} lbar^a f with chain colour (stage36)"""
    return tri_sum(lambda a, c: (O.Vp(a), lb(c), f()), chain_col(perm))


# ------------------------------------------------------------------------------------------------ (e) new three-letter
def three_letter(b):
    """lbar_b^x f^y f^z with every structure-constant colour tensor (6 chains, 10 delta.F); factor order (lbar, f, f)"""
    out = [(f"N[ch {perm}] lb_b f f", O.triple(lb(b), f(), f(), chain_col(perm))) for perm in PERMS]
    out += [(f"N[{n}] lb_b f f", O.triple(lb(b), f(), f(), col)) for n, col in deltaC_cols()]
    return out


def cov_exact(b):
    """lbar f f directions of s_0 of covariant primitives T f (nabla_b f), T in COL2:
    Q(nabla_b f) = nabla_b(Q f) - 2[lbar_b, f]  ->  the lbar f f part is  -2 T f^x [lbar_b, f]^y"""
    out = []
    for cn, col in O.COL2():
        out.append((f"Qex[{cn}] f [lb_b, f]", O.pair(f(), O.bracket(lb(b), f()), col)))
        out.append((f"Qex[{cn}] [lb_b, f] f", O.pair(O.bracket(lb(b), f()), f(), col)))
    return out
