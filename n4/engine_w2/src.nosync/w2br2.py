"""Lane W2 session 3, item (b): EXACT bracket of two position-dependent two-leg functionals (two-injection rule).

Position monomials are momentum injections: F = int x^m f(d_1, d_2) phi phi has, on plane waves, the kernel f(k_1, k_2) at
k_1 + k_2 = -r_1 with x^mu <-> derivative in r_1 (canonical-data rule of w2dens / w2cyc).  For G = int x^n g phi phi (injection
r_2) the bracket {G, F} replaces one leg of F by the image of that leg under the Hamiltonian vector field of G_0 at
NON-conserved momenta: the two-momentum symbol
    {G_0, y_v(k_a)} = sum_w sym2_G[v, w](k_a, k_b) y_w(k_b),     k_b = k_a - r_2,
computed exactly in a three-mode Grassmann model (modes a: k_a, abar: -k_a, b: k_b; G_0's density on (abar, b), both orders;
contraction (a, abar); manuscript bracket, frame Psi: hk2mode.Model56) and fitted as an exact polynomial of degree <= 2 in
(k_a, k_b).  Leg by leg (signs of w2dens._apply_leg):
    leg 1:  blk_R(k1, k2) = sym2(k1 + r2, k1)[s1, s']^T  blk_F(k1 + r2, k2)          -> term (s', s2)
    leg 2:  blk_R(k1, k2) = sg(s1) blk_F(k1, k2 + r2)  sym2(k2 + r2, k2)[s2, s'']    -> term (s1, s'')
so derivatives of G_0 on its contracted leg act on x^n exactly (the term w2dens2.brd_x missed) and derivatives of F on the
transformed leg act on x^n as well.  Canonical data of {x^n G_0, x^m F_0} (|m|, |n| <= 1, or |m| + |n| <= 2 with one side of
degree 0): V(r_1, r_2) on legs (p, -p - r_1 - r_2) and the rule of w2cyc:
    x^mu (F) x^nu (G): alpha += -d_{r1 mu} d_{r2 nu} V, beta^nu += -d_{r1 mu} V, beta^mu += -d_{r2 nu} V, gamma^{mu nu} += -V;
    one side of degree one: alpha += -i d_r V, beta += -i V;  degree two on one side: w2dens.canon rule in that r.
Gates (t_w2br2.py): sym2(k,k) = w2dens.gpoly symbol; G translation invariant: = w2dens.brd exactly; graded antisymmetry with
position dependence on both sides; brd_x where it is valid (G without antifield derivatives, F without derivatives)."""
import itertools
from fractions import Fraction
import numpy as np
import hk2 as H
import hk2mode as HM
import w2dens as D
from grass import GA
C2, GM = HM.C2, HM.GM
OFF, DIM, PAR, SLOTS = D.OFF, D.DIM, D.PAR, D.SLOTS
SCAL = ('c', 'cs', 'cb', 'cbs')
N56 = 56
MON2 = [()] + [(i,) for i in range(8)] + [(i, j) for i in range(8) for j in range(i, 8)]


def _ga_on_modes(M, terms, m1, m2):
    """GA of a density (list of PF terms) restricted to the mode pair {m1, m2} (both orders), colour metric G"""
    acc = {}
    G = C2.G
    gnz = np.argwhere(G != 0)
    for (s1, s2, blk) in terms:
        for (ma, mb) in ((m1, m2), (m2, m1)):
            pa, pb = M.moms[ma], M.moms[mb]
            B = blk(np.asarray(pa, dtype=complex), np.asarray(pb, dtype=complex))
            nz = np.argwhere(np.abs(B) > 1e-13)
            for (i, j) in nz:
                c = complex(B[i, j])
                for (a, b) in gnz:
                    ia = (i, a) if s1 not in SCAL else (a,)
                    jb = (j, b) if s2 not in SCAL else (b,)
                    M.add(acc, H.SF.q2(c) * GM.q2(G[a, b]), [M.y(s1, ia, ma), M.y(s2, jb, mb)])
    return M.ga(acc)


def _decode(M, v):
    t, f, m = M.inv[v]
    if t in SCAL:
        return t, 0, f, m
    comp, col = divmod(f, C2.D)
    return t, comp, col, m


def sym2_at(terms, pg, ka, kb):
    """56 x 56 matrix: {G_0, y_v(mode a)} = sum_w S[v, w] y_w(mode b)"""
    ka = np.asarray(ka, dtype=int); kb = np.asarray(kb, dtype=int)
    M = HM.Model56([ka, -ka, kb], 'new')
    Gga = _ga_on_modes(M, terms, 1, 2)
    pm = [(0, 1), (1, 0)]
    S = np.zeros((N56, N56), dtype=complex)
    PART = {'A': 'As', 'As': 'A', 'ls': 'l', 'l': 'ls', 'cs': 'c', 'c': 'cs', 'cbs': 'cb', 'cb': 'cbs'}
    cols = [b for b in range(C2.D) if C2.GINV[0, b] != 0 or C2.GINV[b, 0] != 0]
    for t in OFF:
        for comp in range(DIM[t]):
            v = M.y(t, (comp, 0) if t not in SCAL else (0,), 0)
            partners = {M.y(PART[t], (comp, b) if t not in SCAL else (b,), 1) for b in cols}
            sub = GA({k: c for k, c in Gga.t.items() if any(x in partners for x in k)})
            if not sub.t:
                continue
            X = M.bracket0(sub, GA.var(v), pg, pm)
            for key, c in X.t.items():
                if c.iszero():
                    continue
                assert len(key) == 1, key
                t2, c2, a2, m2 = _decode(M, key[0])
                assert m2 == 2 and a2 == 0, (t, comp, t2, c2, a2, m2)
                S[OFF[t] + comp, OFF[t2] + c2] += complex(float(c.re), float(c.im))
    return S


class Sym2:
    """exact polynomial (degree <= 2 in the 8 variables (k_a, k_b)) for sym2 of a translation-invariant density"""

    def __init__(self, terms, pg, nsamp=60, seed=7, check=4):
        R = np.random.default_rng(seed)
        pts, mats = [], []
        while len(pts) < nsamp:
            ka = R.integers(-3, 4, 4); kb = R.integers(-3, 4, 4)
            if not ka.any():
                continue
            pts.append(np.concatenate([ka, kb])); mats.append(sym2_at(terms, pg, ka, kb))
        A = np.array([[np.prod([z[i] for i in mo]) if mo else 1.0 for mo in MON2] for z in pts], dtype=complex)
        assert np.linalg.matrix_rank(A) == len(MON2)
        Y = np.array([m.ravel() for m in mats])
        X, *_ = np.linalg.lstsq(A, Y, rcond=None)
        res = float(np.abs(A @ X - Y).max())
        assert res < 1e-8, ('sym2 fit residual', res)
        self.X = X
        for _ in range(check):
            ka = R.integers(-3, 4, 4); kb = R.integers(-3, 4, 4)
            if not ka.any():
                continue
            S = sym2_at(terms, pg, ka, kb)
            assert np.abs(self(ka, kb) - S).max() < 1e-8, 'sym2 check point'
        self.pg = pg

    def __call__(self, ka, kb):
        z = np.concatenate([np.asarray(ka, dtype=complex), np.asarray(kb, dtype=complex)])
        row = np.array([np.prod([z[i] for i in mo]) if mo else 1.0 for mo in MON2], dtype=complex)
        return (row @ self.X).reshape(N56, N56)


def bracket_inj(sym2G, F_terms, r2):
    """{G_{r2}, F} for a (translation-invariant) density F_terms: list of PF terms of the result, functions of (k1, k2);
    the injection r2 of G enters the shifts.  sym2G: Sym2 of G_0 (parity sym2G.pg)."""
    r2 = np.asarray(r2, dtype=complex)
    pg = sym2G.pg
    out = []
    for (s1, s2, blk) in F_terms:
        sg = (-1) ** ((pg + 1) * PAR[s1])
        for sp_ in SLOTS:
            def b1(k1, k2, s1=s1, sp_=sp_, blk=blk):
                k1 = np.asarray(k1, dtype=complex); k2 = np.asarray(k2, dtype=complex)
                Mx = sym2G(k1 + r2, k1)[OFF[s1]:OFF[s1] + DIM[s1], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                return Mx.T @ blk(k1 + r2, k2)
            def b2(k1, k2, s2=s2, sp_=sp_, blk=blk, sg=sg):
                k1 = np.asarray(k1, dtype=complex); k2 = np.asarray(k2, dtype=complex)
                Mx = sym2G(k2 + r2, k2)[OFF[s2]:OFF[s2] + DIM[s2], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                return sg * (blk(k1, k2 + r2) @ Mx)
            out.append((sp_, s2, b1))
            out.append((s1, sp_, b2))
    return out


def _val(terms, t1, u1, t2, u2, p, rtot):
    k1 = np.asarray(p, dtype=complex); k2 = -k1 - np.asarray(rtot, dtype=complex)
    return sum((D.term_value(tm, t1, u1, k1, t2, u2, k2) for tm in terms), 0j)


TV = D.TV
W1, W2 = D.W1, D.W2
E4 = np.eye(4)


def canon_bracket(sym2G, mG, F, t1, u1, t2, u2, p):
    """canonical data (alpha, beta[4], gamma{(r,s)}) of {x^{mG} G_0, F}, F a PF (monomials of degree <= 2 - |mG|), mG = () or
    (nu,); G_0 translation invariant with two-momentum symbol sym2G."""
    alpha = 0j; beta = [0j] * 4; gamma = {}
    def V(mono, r1, r2):
        terms = F.d.get(mono, [])
        if not terms:
            return 0j
        return _val(bracket_inj(sym2G, terms, r2), t1, u1, t2, u2, p, np.asarray(r1) + np.asarray(r2))
    Z = np.zeros(4)
    for mono in F.d:
        if not F.d[mono]:
            continue
        dF, dG = len(mono), len(mG)
        if dF == 0 and dG == 0:
            alpha += V(mono, Z, Z)
        elif dF + dG == 1:
            if dF == 1:
                mu = mono[0]; f = lambda t: V(mono, t * E4[mu], Z)
            else:
                mu = mG[0]; f = lambda t: V(mono, Z, t * E4[mu])
            vals = [f(t) for t in TV]
            alpha += -1j * sum(c * v for c, v in zip(W1, vals))
            beta[mu] += -1j * vals[0]
        elif dF == 1 and dG == 1:
            mu, nu = mono[0], mG[0]
            # mixed derivative d_{r1 mu} d_{r2 nu} by the tensor stencil, first derivatives by single stencils
            v00 = V(mono, Z, Z)
            d1 = sum(c * V(mono, t * E4[mu], Z) for c, t in zip(W1, TV))
            d2 = sum(c * V(mono, Z, t * E4[nu]) for c, t in zip(W1, TV))
            d12 = sum(ci * cj * V(mono, ti * E4[mu], tj * E4[nu]) for ci, ti in zip(W1, TV) for cj, tj in zip(W1, TV)
                      if ci != 0 and cj != 0)
            alpha += -d12
            beta[nu] += -d1
            beta[mu] += -d2
            key = (min(mu, nu), max(mu, nu))
            gamma[key] = gamma.get(key, 0j) - v00
        elif dF == 2 and dG == 0:
            r, s = mono
            f = lambda rv: V(mono, rv, Z)
            alpha, beta, gamma = _deg2(f, r, s, alpha, beta, gamma)
        elif dF == 0 and dG == 1 and False:
            pass
        else:
            raise NotImplementedError('canonical data for monomial degrees (%d, %d)' % (dF, dG))
    return alpha, beta, gamma


def _deg2(f, r, s, alpha, beta, gamma):
    if r == s:
        vals = [f(t * E4[r]) for t in TV]
        alpha += -sum(c * v for c, v in zip(W2, vals))
        beta[r] += -2 * sum(c * v for c, v in zip(W1, vals))
        gamma[(r, r)] = gamma.get((r, r), 0j) - vals[0]
    else:
        vr = [f(t * E4[r]) for t in TV]; vs_ = [f(t * E4[s]) for t in TV]; vrs = [f(t * (E4[r] + E4[s])) for t in TV]
        d2 = lambda vv: sum(c * v for c, v in zip(W2, vv))
        alpha += -(d2(vrs) - d2(vr) - d2(vs_)) / 2
        beta[s] += -sum(c * v for c, v in zip(W1, vr))
        beta[r] += -sum(c * v for c, v in zip(W1, vs_))
        gamma[(r, s)] = gamma.get((r, s), 0j) - vr[0]
    return alpha, beta, gamma


def canon_vec(a, b, g):
    return [a] + list(b) + [g.get(k, 0j) for k in D.MONOS2]


def canon_bracket_pf(sym2_of, G, F, t1, u1, t2, u2, p):
    """{G, F} for G a PF with monomials () and (nu,) (each monomial's density -> its own Sym2 via sym2_of(mono)), F any PF
    of degree <= 1 (or degree <= 2 if G is translation invariant)"""
    tot = np.zeros(15, dtype=complex)
    for mG, terms in G.d.items():
        if not terms:
            continue
        sG = sym2_of(mG)
        a, b, g = canon_bracket(sG, mG, F, t1, u1, t2, u2, p)
        tot += np.array(canon_vec(a, b, g))
    return tot
