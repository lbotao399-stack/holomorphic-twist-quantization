"""Twisted non-Abelian N=1 super Yang-Mills in BV form on momentum modes.

Free part and conventions as in stage 1 (xi = (1,0), gauge fermion
Psi = Tr c'(d.V + iD)).  The interaction is written as a sum of colour-traced
structures with UNKNOWN coefficients, which are solved from the classical
master equation at cubic and quartic order.
"""
from color import *
import sympy as sp
from bvlin import SIG as _SIG, SIGB as _SIGB, EPS as _EPS, sig2 as _sig2

G = lambda M: [[gq(sp.nsimplify(M[a, b])) for b in range(2)] for a in range(2)]
SIG, SIGB, EPS = [G(m) for m in _SIG], [G(m) for m in _SIGB], G(_EPS)
SIG2 = [[G(_sig2(mu, nu)) for nu in range(4)] for mu in range(4)]
XI = (gq(1), gq(0))
NF, N = 12, 24
PAR_F = [0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0]            # V1-4, lam1-2, lamb1-2, D, c, cp, B
PAR = PAR_F + [1 - p for p in PAR_F]
NAMES = ["V1", "V2", "V3", "V4", "lam1", "lam2", "lamb1", "lamb2", "D", "c", "cp", "B"]


def lin(coeffs, fields):
    out = None
    for cf, f in zip(coeffs, fields):
        if cf:
            out = cf * f if out is None else out + cf * f
    return out


def xi_eps_sig(mu):
    """row vector xi^T eps sigma^mu"""
    return [sum((XI[a] * EPS[a][b] * SIG[mu][b][c] for a in range(2) for b in range(2)), gq(0)) for c in range(2)]


def structures(md, nf=NF):
    """nf = number of fields per mode (antifield offset); larger when matter is added"""
    S = md.S
    F_ = md.field
    V = [F_(mu) for mu in range(4)]
    lam, lamb = [F_(4), F_(5)], [F_(6), F_(7)]
    D, c, cp, B = F_(8), F_(9), F_(10), F_(11)
    Vs = [F_(nf + mu) for mu in range(4)]
    lams, lambs = [F_(nf + 4), F_(nf + 5)], [F_(nf + 6), F_(nf + 7)]
    Ds, cs, cps, Bs = F_(nf + 8), F_(nf + 9), F_(nf + 10), F_(nf + 11)
    f = [[V[nu].d(mu) - V[mu].d(nu) for nu in range(4)] for mu in range(4)]
    tr = lambda A: trace(S, A)
    add = S.add
    half, quarter = Fr(1, 2), Fr(1, 4)

    # ---------------- free minimal action (stage-1 coefficients) ----------------
    S2 = {}
    for mu in range(4):
        for nu in range(4):
            S2 = add(S2, tr(quarter * (f[mu][nu] * f[mu][nu])))
        for a in range(2):
            for b in range(2):
                for cc in range(2):
                    co = II * EPS[a][b] * SIGB[mu][b][cc]
                    if co:
                        S2 = add(S2, tr(co * (lamb[a] * lam[cc].d(mu))))
        row = xi_eps_sig(mu)
        S2 = add(S2, tr(Vs[mu] * (c.d(mu) + lin(row, lamb))))
        S2 = add(S2, tr(Ds * (II * lin(row, [l.d(mu) for l in lamb]))))
    S2 = add(S2, tr(-half * (D * D)))
    for al in range(2):
        acc = XI[al] * D if XI[al] else None
        for mu in range(4):
            for nu in range(4):
                co = -II * sum((SIG2[mu][nu][al][b] * XI[b] for b in range(2)), gq(0))
                if co:
                    acc = co * f[mu][nu] if acc is None else acc + co * f[mu][nu]
        if acc is not None:
            S2 = add(S2, tr(lams[al] * acc))
    S2 = add(S2, tr(cps * B))

    # ---------------- cubic structures ----------------
    T = {}
    acc = {}
    for mu in range(4):
        for nu in range(4):
            acc = add(acc, tr(f[mu][nu] * comm(V[mu], V[nu])))
    T["f[V,V]"] = acc
    acc = {}
    for mu in range(4):
        for a in range(2):
            for b in range(2):
                for cc in range(2):
                    co = II * EPS[a][b] * SIGB[mu][b][cc]
                    if co:
                        acc = add(acc, tr(co * (lamb[a] * comm(V[mu], lam[cc]))))
    T["lamb[V,lam]"] = acc
    acc = {}
    for mu in range(4):
        acc = add(acc, tr(Vs[mu] * comm(V[mu], c)))
    T["V+[V,c]"] = acc
    T["lam+[lam,c]"] = add(*[tr(lams[a] * comm(lam[a], c)) for a in range(2)])
    T["lamb+[lamb,c]"] = add(*[tr(lambs[a] * comm(lamb[a], c)) for a in range(2)])
    T["D+[D,c]"] = tr(Ds * comm(D, c))
    T["c+cc"] = tr(cs * (c * c))
    acc = {}
    for al in range(2):
        for mu in range(4):
            for nu in range(4):
                co = sum((SIG2[mu][nu][al][b] * XI[b] for b in range(2)), gq(0))
                if co:
                    acc = add(acc, tr(co * (lams[al] * comm(V[mu], V[nu]))))
    T["lam+ sig xi [V,V]"] = acc
    acc = {}
    for mu in range(4):
        row = xi_eps_sig(mu)
        acc = add(acc, tr(Ds * lin(row, [comm(V[mu], l) for l in lamb])))
    T["D+ xi sig [V,lamb]"] = acc

    # ---------------- quartic structure ----------------
    acc = {}
    for mu in range(4):
        for nu in range(4):
            cm = comm(V[mu], V[nu])
            acc = add(acc, tr(cm * cm))
    Tq = acc

    # ---------------- gauge fermion ----------------
    gf = II * D
    for mu in range(4):
        gf = gf + V[mu].d(mu)
    Psi = tr(cp * gf)
    return S2, T, Tq, Psi


# ---------------- brackets with an index for speed ----------------
def index(p):
    idx = {}
    for m, cf in p.items():
        for g in set(m):
            idx.setdefault(g, {})[m] = cf
    return idx


def bracket(S, F, Gp):
    """(F,G) = d_r F/dPhi d_l G/dPhi^+ - d_r F/dPhi^+ d_l G/dPhi"""
    iF, iG = index(F), index(Gp)
    par = S.par

    def dr(sub, g):
        out = {}
        for m, cf in sub.items():
            pm = sum(par[h] for h in m) % 2
            s = -1 if (par[g] and (pm + 1) % 2) else 1
            for mm, v in S.dl(g, {m: cf}).items():
                out[mm] = out.get(mm, gq(0)) + v * s
        return out
    out = {}
    for f, a in S.pairs:
        if f in iF and a in iG:
            out = S.add(out, S.mul(dr(iF[f], f), S.dl(a, iG[a])))
        if a in iF and f in iG:
            out = S.sub(out, S.mul(dr(iF[a], a), S.dl(f, iG[f])))
    return out


def nullspace(vectors):
    """nullspace of sum_k x_k vectors[k] = 0 ; vectors are engine polynomials"""
    keys = sorted({m for v in vectors for m in v})
    rows = [[v.get(m, gq(0)) for v in vectors] for m in keys]
    nk = len(vectors)
    piv, r = [], 0
    for col in range(nk):
        pr = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = gq(1) / rows[r][col]
        rows[r] = [x * inv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                fac = rows[i][col]
                rows[i] = [x - fac * y for x, y in zip(rows[i], rows[r])]
        piv.append(col)
        r += 1
    free = [k for k in range(nk) if k not in piv]
    basis = []
    for fcol in free:
        x = [gq(0)] * nk
        x[fcol] = gq(1)
        for i, pc in enumerate(piv):
            x[pc] = gq(0) - rows[i][fcol]
        basis.append(x)
    return basis


def gauge_fix(S, pol, Psi):
    """canonical transformation Phi^+ -> Phi^+ + d_l Psi / d Phi"""
    U = {g: {g: gq(1)} for g in range(S.n)}
    iP = index(Psi)
    for f, a in S.pairs:
        if f in iP:
            for mono, cf in S.dl(f, iP[f]).items():
                (j,) = mono
                U[a][j] = U[a].get(j, gq(0)) + cf
    return S.automorphism(U)(pol)
