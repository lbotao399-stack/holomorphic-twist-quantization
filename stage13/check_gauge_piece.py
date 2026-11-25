"""Stage 13: the pure-gauge piece of the admissible deformation complex for a GENERAL Lie algebra.

Functionals with one B leg and no matter are F_X = int <B, X(A)> for a vector field X on
A = c + A_k theta^k + a theta^1 theta^2  (values in g), and the differential is [Q, X] with

    Q c = (1/2)[c, c],   Q A_k = -d_k c + [c, A_k],   Q a = eps^{kl} d_k A_l + [c, a] + (1/2) eps^{kl} [A_k, A_l].

Admissible X:
    degree -1 :  E_m:  c -> m0 c,  A -> m1 A,  a -> m2 a,              m_q in Z = End_g(g)
    degree  0 :  X c = (1/2) T00(c,c),  X A_k = -K0 d_k c + T01(c, A_k),
                 X a = K1 eps d_k A_l + T02(c, a) + (1/2) eps T11(A_k, A_l),
                 K_q in Z,  T00, T11 in Hom_g(Lambda^2 g, g),  T01, T02 in Hom_g(g x g, g).

Nothing about g is assumed: the invariant maps are computed from the structure constants.
Claim checked:  H^-1 = { m in Z : m [g,g] = 0 },   H^0 = (invariant 2-cocycles) / { m [ , ] },
both zero for semisimple g.  Controls: a reductive algebra, where H^-1 is not zero.
"""
import sys, os, json, time, itertools
HERE13 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE13, "..", "stage2"))
from fractions import Fraction as Fr
from superpoly import Space, gq, GQ


# ------------------------------------------------------------------ Lie algebras as structure constants
def from_matrices(basis, coords):
    """structure constants from a matrix basis; coords(M) -> coordinates of M in the basis"""
    n = len(basis)
    mul = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(len(A))) for j in range(len(A))] for i in range(len(A))]
    f = [[None] * n for _ in range(n)]
    for a in range(n):
        for b in range(n):
            AB, BA = mul(basis[a], basis[b]), mul(basis[b], basis[a])
            C = [[AB[i][j] - BA[i][j] for j in range(len(AB))] for i in range(len(AB))]
            f[a][b] = {c: v for c, v in enumerate(coords(C)) if v}
    return f


def unit(N, i, j):
    return [[Fr(1) if (r, s) == (i, j) else Fr(0) for s in range(N)] for r in range(N)]


def sl(N):
    off = [(i, j) for i in range(N) for j in range(N) if i != j]
    basis = [unit(N, i, j) for i, j in off]
    for i in range(N - 1):
        H = unit(N, i, i); H[i + 1][i + 1] = Fr(-1)
        basis.append(H)
    def coords(M):
        out = [M[i][j] for i, j in off]
        acc = Fr(0)
        for i in range(N - 1):                     # M_ii = h_i - h_{i-1}
            acc += M[i][i]
            out.append(acc)
        return out
    return from_matrices(basis, coords)


def so(N):
    idx = [(i, j) for i in range(N) for j in range(i + 1, N)]
    def L(i, j):
        M = unit(N, i, j); M[j][i] = Fr(-1)
        return M
    return from_matrices([L(i, j) for i, j in idx], lambda M: [M[i][j] for i, j in idx])


def direct_sum(f1, f2):
    n1, n2 = len(f1), len(f2)
    f = [[{} for _ in range(n1 + n2)] for _ in range(n1 + n2)]
    for a in range(n1):
        for b in range(n1):
            f[a][b] = dict(f1[a][b])
    for a in range(n2):
        for b in range(n2):
            f[n1 + a][n1 + b] = {n1 + c: v for c, v in f2[a][b].items()}
    return f


ABELIAN1 = [[{}]]


# ------------------------------------------------------------------ sparse exact linear algebra
def nullspace(rows, nvars):
    """rows: iterable of {var: Fraction}; returns a basis of {x : row . x = 0 for all rows}"""
    piv = {}
    for row in rows:
        row = {k: v for k, v in row.items() if v}
        while row:
            k = min(row)
            if k not in piv:
                inv = 1 / row[k]
                piv[k] = {j: v * inv for j, v in row.items()}
                break
            p = piv[k]; fac = row[k]
            for j, v in p.items():
                nv = row.get(j, 0) - fac * v
                if nv:
                    row[j] = nv
                else:
                    row.pop(j, None)
    # back substitution: express pivot variables through free ones
    free = [k for k in range(nvars) if k not in piv]
    order = sorted(piv, reverse=True)
    basis = []
    for fr in free:
        x = {fr: Fr(1)}
        for k in order:
            s = sum((v * x.get(j, 0) for j, v in piv[k].items() if j != k), Fr(0))
            if s:
                x[k] = -s
        basis.append(x)
    return basis


def rank(vectors):
    piv, r = {}, 0
    for row in vectors:
        row = {k: v for k, v in row.items() if v}
        while row:
            k = min(row)
            if k not in piv:
                inv = 1 / row[k]
                piv[k] = {j: v * inv for j, v in row.items()}
                r += 1
                break
            p = piv[k]; fac = row[k]
            for j, v in p.items():
                nv = row.get(j, 0) - fac * v
                if nv:
                    row[j] = nv
                else:
                    row.pop(j, None)
    return r


# ------------------------------------------------------------------ invariant maps
def centroid(f):
    """Z = End_g(g): {(c, a): m^c_a} with m([g, a]) = [g, m(a)]"""
    n = len(f)
    var = lambda c, a: c * n + a
    rows = []
    for g in range(n):
        for a in range(n):
            rows_c = {}
            for d, v in f[g][a].items():             # m([g,a])^c = f_ga^d m^c_d
                for c in range(n):
                    rows_c.setdefault(c, {})
                    rows_c[c][var(c, d)] = rows_c[c].get(var(c, d), 0) + v
            for d in range(n):                       # [g, m(a)]^c = m^d_a f_gd^c
                for c, v in f[g][d].items():
                    rows_c.setdefault(c, {})
                    rows_c[c][var(d, a)] = rows_c[c].get(var(d, a), 0) - v
            rows += list(rows_c.values())
    sols = nullspace(rows, n * n)
    return [{(k // n, k % n): v for k, v in s.items()} for s in sols]


def invariant_bilinear(f):
    """Hom_g(g x g, g): {(c, a, b): T^c_ab}"""
    n = len(f)
    var = lambda c, a, b: (c * n + a) * n + b
    rows = []
    for g in range(n):
        for a in range(n):
            for b in range(n):
                rows_c = {}
                for d, v in f[g][a].items():         # T([g,a], b)^c
                    for c in range(n):
                        rows_c.setdefault(c, {})
                        rows_c[c][var(c, d, b)] = rows_c[c].get(var(c, d, b), 0) + v
                for d, v in f[g][b].items():         # T(a, [g,b])^c
                    for c in range(n):
                        rows_c.setdefault(c, {})
                        rows_c[c][var(c, a, d)] = rows_c[c].get(var(c, a, d), 0) + v
                for d in range(n):                   # - [g, T(a,b)]^c
                    for c, v in f[g][d].items():
                        rows_c.setdefault(c, {})
                        rows_c[c][var(d, a, b)] = rows_c[c].get(var(d, a, b), 0) - v
                rows += list(rows_c.values())
    sols = nullspace(rows, n ** 3)
    return [{(k // (n * n), (k // n) % n, k % n): v for k, v in s.items()} for s in sols]


def antisymmetric_part(Ts, n):
    """a basis of the antisymmetric invariant maps, from a basis of all invariant maps"""
    anti = []
    for T in Ts:
        A = {}
        for (c, a, b), v in T.items():
            A[(c, a, b)] = A.get((c, a, b), 0) + v / 2
            A[(c, b, a)] = A.get((c, b, a), 0) - v / 2
        anti.append({k: v for k, v in A.items() if v})
    key = lambda c, a, b: (c * n + a) * n + b
    out, piv = [], []
    for A in anti:                                   # extract a basis
        if rank([{key(*k): v for k, v in B.items()} for B in out + [A]]) > len(out):
            out.append(A)
    return out


# ------------------------------------------------------------------ the complex
class Fields:
    def __init__(self, n):
        self.n = n
        par, name = [], []
        def block(label, parity, count):
            start = len(par)
            for i in range(count):
                for a in range(n):
                    par.append(parity); name.append((label, i, a))
            return start
        self.c = block("c", 1, 1)
        self.A = block("A", 0, 2)                    # A_k
        self.a = block("a", 1, 1)
        self.dc = block("dc", 1, 2)                  # d_k c
        self.dA = block("dA", 0, 4)                  # d_k A_l, index 2k + l
        self.ddc = block("ddc", 1, 3)                # d_k d_l c, (k,l) in (00, 01, 11)
        self.S = Space(par, [])
        self.name = name
        self.base = list(range(self.c, self.a + n))
    g_c = lambda s, a: s.c + a
    g_A = lambda s, k, a: s.A + k * s.n + a
    g_a = lambda s, a: s.a + a
    g_dc = lambda s, k, a: s.dc + k * s.n + a
    g_dA = lambda s, k, l, a: s.dA + (2 * k + l) * s.n + a
    g_ddc = lambda s, k, l, a: s.ddc + (min(k, l) + max(k, l)) * s.n + a

    def total_derivative(self, k):
        """d_k as a column-wise linear map on generators"""
        T = {}
        for a in range(self.n):
            T[self.g_c(a)] = {self.g_dc(k, a): gq(1)}
            for l in range(2):
                T[self.g_A(l, a)] = {self.g_dA(k, l, a): gq(1)}
                T[self.g_dc(l, a)] = {self.g_ddc(k, l, a): gq(1)}
        return self.S.derivation(T, 0)


def apply_vf(S, V, parity, p):
    """the derivation with V[g] = image of the generator g, acting on the polynomial p"""
    par, out = S.par, {}
    for mono, cf in p.items():
        for pos, g in enumerate(mono):
            img = V.get(g)
            if not img:
                continue
            sign = -1 if (parity and sum(par[h] for h in mono[:pos]) % 2) else 1
            term = S.mul(S.mul({mono[:pos]: gq(1)}, img), {mono[pos + 1:]: gq(1)})
            out = S.add(out, S.scale(cf * sign, term))
    return out


def bilinear(S, T, x, y):
    """T(x, y)^c = T^c_ab x^a y^b for lists x, y of polynomials (one per Lie index); T as {(c,a,b): v}"""
    n = len(x)
    out = [{} for _ in range(n)]
    for (c, a, b), v in T.items():
        out[c] = S.add(out[c], S.scale(v, S.mul(x[a], y[b])))
    return out


def linear(S, m, x):
    n = len(x)
    out = [{} for _ in range(n)]
    for (c, a), v in m.items():
        out[c] = S.add(out[c], S.scale(v, x[a]))
    return out


def analyse(tag, f):
    t0 = time.time()
    n = len(f)
    F = Fields(n); S = F.S
    gen = lambda g: {(g,): gq(1)}
    c = [gen(F.g_c(a)) for a in range(n)]
    A = [[gen(F.g_A(k, a)) for a in range(n)] for k in range(2)]
    aa = [gen(F.g_a(a)) for a in range(n)]
    dc = [[gen(F.g_dc(k, a)) for a in range(n)] for k in range(2)]
    dA = [[[gen(F.g_dA(k, l, a)) for a in range(n)] for l in range(2)] for k in range(2)]
    fT = {(cc, a, b): v for a in range(n) for b in range(n) for cc, v in f[a][b].items()}
    Zb = centroid(f)
    Tb = invariant_bilinear(f)
    Ab = antisymmetric_part(Tb, n)
    add = lambda *ps: [S.add(*[p[i] for p in ps]) for i in range(n)]
    sc = lambda s, p: [S.scale(s, q) for q in p]
    D = [F.total_derivative(k) for k in range(2)]

    def vector_field(K0, K1, T00, T01, T02, T11):
        """X on the base fields, prolonged to the first jets"""
        V = {}
        Xc = sc(Fr(1, 2), bilinear(S, T00, c, c))
        XA = [add(sc(-1, linear(S, K0, dc[k])), bilinear(S, T01, c, A[k])) for k in range(2)]
        eps_dA = add(dA[0][1], sc(-1, dA[1][0]))
        eps_AA = add(bilinear(S, T11, A[0], A[1]), sc(-1, bilinear(S, T11, A[1], A[0])))
        Xa = add(linear(S, K1, eps_dA), bilinear(S, T02, c, aa), sc(Fr(1, 2), eps_AA))
        for a in range(n):
            V[F.g_c(a)] = Xc[a]; V[F.g_a(a)] = Xa[a]
            for k in range(2):
                V[F.g_A(k, a)] = XA[k][a]
        for a in range(n):
            for k in range(2):
                V[F.g_dc(k, a)] = D[k](Xc[a])
                for l in range(2):
                    V[F.g_dA(k, l, a)] = D[k](XA[l][a])
        return V
    ident = {(a, a): Fr(1) for a in range(n)}
    Q = vector_field(ident, ident, fT, fT, fT, fT)
    Q2 = all(not apply_vf(S, Q, 1, Q[g]) for g in F.base)

    def flat(vals):
        out = {}
        for g, p in vals.items():
            for mono, cf in p.items():
                assert cf.im == 0
                out[(g, mono)] = cf.re
        return out
    zero = {}
    Xs, labels = [], []
    for i, m in enumerate(Zb):
        Xs.append(vector_field(m, zero, zero, zero, zero, zero)); labels.append(("K0", i))
        Xs.append(vector_field(zero, m, zero, zero, zero, zero)); labels.append(("K1", i))
    for i, T in enumerate(Ab):
        Xs.append(vector_field(zero, zero, T, zero, zero, zero)); labels.append(("T00", i))
        Xs.append(vector_field(zero, zero, zero, zero, zero, T)); labels.append(("T11", i))
    for i, T in enumerate(Tb):
        Xs.append(vector_field(zero, zero, zero, T, zero, zero)); labels.append(("T01", i))
        Xs.append(vector_field(zero, zero, zero, zero, T, zero)); labels.append(("T02", i))
    # differential on degree 0: [Q, X] = Q X + X Q on the base fields
    dX = [flat({g: S.add(apply_vf(S, Q, 1, X[g]), apply_vf(S, X, 1, Q[g])) for g in F.base}) for X in Xs]
    keys = {k: i for i, k in enumerate(sorted({k for v in dX for k in v}, key=repr))}
    rows = {}
    for j, v in enumerate(dX):
        for k, cf in v.items():
            rows.setdefault(keys[k], {})[j] = cf
    ker = nullspace(rows.values(), len(Xs))
    # degree -1: scalings, [Q, E] = Q E - E Q
    comp = lambda X: flat({g: X[g] for g in F.base})
    images, n_minus = [], 0
    for m in Zb:
        for q in range(3):
            E = {}
            mc, mA, ma = (m if q == 0 else zero), (m if q == 1 else zero), (m if q == 2 else zero)
            Ec, Ea = linear(S, mc, c), linear(S, ma, aa)
            EA = [linear(S, mA, A[k]) for k in range(2)]
            for a in range(n):
                E[F.g_c(a)] = Ec[a]; E[F.g_a(a)] = Ea[a]
                for k in range(2):
                    E[F.g_A(k, a)] = EA[k][a]
            for a in range(n):
                for k in range(2):
                    E[F.g_dc(k, a)] = D[k](Ec[a])
                    for l in range(2):
                        E[F.g_dA(k, l, a)] = D[k](EA[l][a])
            images.append(flat({g: S.sub(apply_vf(S, Q, 1, E[g]), apply_vf(S, E, 0, Q[g])) for g in F.base}))
            n_minus += 1
    comps = [comp(X) for X in Xs]
    # the formula of the lemma for [Q, E_m]
    mf = lambda m, s_: {(cc, a, b): s_ * sum((m.get((cc, d), 0) * v for d, v in f[a][b].items()), Fr(0))
                        for cc in range(n) for a in range(n) for b in range(n)}
    clean = lambda T: {k: v for k, v in T.items() if v}
    neg = lambda m: {k: -v for k, v in m.items()}
    formula_ok, j = True, 0
    for m in Zb:
        want = [vector_field(neg(m), zero, clean(mf(m, -1)), clean(mf(m, -1)), clean(mf(m, -1)), zero),      # m_0 = m
                vector_field(m, neg(m), zero, zero, zero, clean(mf(m, -2))),                                # m_1 = m
                vector_field(zero, m, zero, zero, zero, clean(mf(m, 1)))]                                   # m_2 = m
        for q in range(3):
            diff = dict(images[j])
            for k, w in comp(want[q]).items():
                diff[k] = diff.get(k, 0) - w
            formula_ok = formula_ok and not any(diff.values())
            j += 1
    ckeys = {k: i for i, k in enumerate(sorted({k for v in comps + images for k in v}, key=repr))}
    tov = lambda v: {ckeys[k]: cf for k, cf in v.items()}
    r_img = rank([tov(v) for v in images])
    in_C0 = rank([tov(v) for v in comps]) == rank([tov(v) for v in comps + images])
    # the closed elements span the image plus nothing else?
    closed = []
    for x in ker:
        v = {}
        for j, cf in x.items():
            for k, w in comps[j].items():
                v[k] = v.get(k, 0) + cf * w
        closed.append(tov({k: w for k, w in v.items() if w}))
    img_in_ker = rank(closed) == rank(closed + [tov(v) for v in images])
    # invariant antisymmetric 2-cocycles (Chevalley-Eilenberg), directly
    def cocycle_defect(T):
        out = {}
        for x, y, z in itertools.combinations(range(n), 3):
            for (u, v, w, sg) in ((x, y, z, 1), (y, z, x, 1), (z, x, y, 1)):
                # [u, T(v,w)] - T([u,v], w)
                for (cc, a, b), tv in T.items():
                    if (a, b) == (v, w):
                        for e, fv in f[u][cc].items():
                            out[(x, y, z, e)] = out.get((x, y, z, e), 0) + fv * tv
                for d, fv in f[u][v].items():
                    for (cc, a, b), tv in T.items():
                        if (a, b) == (d, w):
                            out[(x, y, z, cc)] = out.get((x, y, z, cc), 0) - fv * tv
        return {k: v for k, v in out.items() if v}
    cd = [cocycle_defect(T) for T in Ab]
    ck = {k: i for i, k in enumerate(sorted({k for v in cd for k in v}))}
    crow = {}
    for j, v in enumerate(cd):
        for k, cf in v.items():
            crow.setdefault(ck[k], {})[j] = cf
    n_coc = len(nullspace(crow.values(), len(Ab)))
    # the relations of the lemma on the closed elements
    def tensor(x, label, basis):
        out = {}
        for j, cf in x.items():
            if labels[j][0] == label:
                for k, v in basis[labels[j][1]].items():
                    out[k] = out.get(k, 0) + cf * v
        return clean(out)
    rel_ok = True
    for x in ker:
        K0, K1 = tensor(x, "K0", Zb), tensor(x, "K1", Zb)
        T00, T11 = tensor(x, "T00", Ab), tensor(x, "T11", Ab)
        T01, T02 = tensor(x, "T01", Tb), tensor(x, "T02", Tb)
        dK = clean({k: K1.get(k, 0) - K0.get(k, 0) for k in set(K0) | set(K1)})
        want11 = clean({k: T00.get(k, 0) + mf(dK, 1).get(k, 0) for k in set(T00) | set(mf(dK, 1))})
        rel_ok = rel_ok and T01 == T00 and T02 == T00 and T11 == want11
    res = {"dimension": n, "Q^2 = 0": bool(Q2), "formula for [Q, E_m]": bool(formula_ok),
           "closed elements satisfy T01 = T02 = T00 and T11 = T00 + (K1 - K0)[ , ]": bool(rel_ok),
           "dim Z, dim Hom_g(g x g, g), dim Hom_g(Lambda^2 g, g)": [len(Zb), len(Tb), len(Ab)],
           "dim C^-1, dim C^0": [n_minus, len(Xs)],
           "rank of delta on C^-1": r_img, "dim ker of delta on C^0": len(ker),
           "image lies in C^0 and in the kernel": bool(in_C0 and img_in_ker),
           "invariant antisymmetric 2-cocycles": n_coc,
           "dim ker = 2 dim Z + (invariant 2-cocycles)": len(ker) == 2 * len(Zb) + n_coc,
           "H^-1": n_minus - r_img, "H^0": len(ker) - r_img, "seconds": round(time.time() - t0, 1)}
    print(tag, res, flush=True)
    return res


if __name__ == "__main__":
    algebras = {"sl(2)": sl(2), "sl(2) + sl(2)": direct_sum(sl(2), sl(2)), "sl(3)": sl(3), "so(5)": so(5),
                "control, reductive: sl(2) + u(1)": direct_sum(sl(2), ABELIAN1)}
    log = {tag: analyse(tag, f) for tag, f in algebras.items()}
    json.dump(log, open(os.path.join(HERE13, "check_gauge_piece.json"), "w"), indent=1)
