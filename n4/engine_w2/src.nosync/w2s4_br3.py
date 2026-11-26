"""Lane W2 session 4, item (b): canonical data up to position degree THREE of the bracket {x^n G_0, x^m F_0} of two two-leg
functionals (|n| <= 1, |m| <= 2), extending w2br2.canon_bracket (which stops at total degree two).

V(r1, r2) = value of the two-injection bracket density (w2br2.bracket_inj, injection r2 at G, r1 at F) on the legs (p, -p - r1 - r2).
Rule (w2s4_KE docstring): component(m+n minus S) += (-i)^{|m|+|n|} d^S V(0), S any subset of the positions, the derivative of a
position of m in r1 and of n in r2.  For the brackets used here V is a polynomial of degree <= 2 in the injections (weights of
the blocks; checked at an extra point on every evaluation: the cubic part must vanish), so the derivatives come from the points
0, +-e_a, and e_a + e_b (one per pair of variables).  Components: alpha, beta^mu, gamma^{rs} (r <= s), delta^{rst} (r <= s <= t)."""
import itertools
import numpy as np
import w2br2 as B2
import w2dens as D
import w2s4_psi as PS
E4 = np.eye(4)
COMP = PS.COMP


def _V(sym2G, terms, r1, r2, t1, u1, t2, u2, p):
    return B2._val(B2.bracket_inj(sym2G, terms, r2), t1, u1, t2, u2, p, np.asarray(r1) + np.asarray(r2))


def canon_bracket3(sym2G, mG, F, t1, u1, t2, u2, p, check=True):
    out = np.zeros(35, dtype=complex)
    for mono, terms in F.d.items():
        if not terms:
            continue
        pos = list(mono) + list(mG)                    # positions: those of F (injection r1), then of G (injection r2)
        nF = len(mono)
        k = len(pos)
        # variables: distinct (injection, direction) pairs
        var = []
        for i, ix in enumerate(pos):
            v = ('F' if i < nF else 'G', ix)
            if v not in var:
                var.append(v)
        nv = len(var)
        def point(coeffs):
            r1 = np.zeros(4); r2 = np.zeros(4)
            for (inj, ix), c in zip(var, coeffs):
                if inj == 'F':
                    r1 = r1 + c * E4[ix]
                else:
                    r2 = r2 + c * E4[ix]
            return _V(sym2G, terms, r1, r2, t1, u1, t2, u2, p)
        cache = {}
        def Vc(cs):
            cs = tuple(cs)
            if cs not in cache:
                cache[cs] = point(cs)
            return cache[cs]
        z = [0] * nv
        V0 = Vc(z)
        d1, d2 = {}, {}
        for a in range(nv):
            ep = list(z); ep[a] = 1; em = list(z); em[a] = -1
            d1[a] = (Vc(ep) - Vc(em)) / 2
            d2[(a, a)] = Vc(ep) + Vc(em) - 2 * V0
        for a in range(nv):
            for b in range(a + 1, nv):
                ea = list(z); ea[a] = 1; ea[b] = 1
                # V(e_a + e_b) = V0 + d_a + d_b + (d_aa + d_bb)/2 + d_ab
                d2[(a, b)] = Vc(ea) - V0 - d1[a] - d1[b] - (d2[(a, a)] + d2[(b, b)]) / 2
        if check and nv >= 1:
            ones = [1] * nv
            pred = V0 + sum(d1[a] for a in range(nv)) + sum(d2[(a, a)] / 2 for a in range(nv)) + \
                sum(d2[(a, b)] for a in range(nv) for b in range(a + 1, nv))
            assert abs(Vc(ones) - pred) < 1e-7 * (1 + abs(pred)), ('cubic part of the bracket density', mono, mG)
        def deriv(S):
            idx = sorted(var.index(('F' if i < nF else 'G', pos[i])) for i in S)
            if len(idx) == 0:
                return V0
            if len(idx) == 1:
                return d1[idx[0]]
            if len(idx) == 2:
                return d2[(idx[0], idx[1])]
            return 0.0                                  # third derivatives of a polynomial of degree <= 2
        fac = (-1j) ** k
        for S in itertools.product((0, 1), repeat=k):
            Sp = [i for i in range(k) if S[i]]
            rest = tuple(sorted(pos[i] for i in range(k) if not S[i]))
            out[COMP[rest]] += fac * deriv(Sp)
    return out


def canon_bracket3_pf(sym2_of, G, F, t1, u1, t2, u2, p):
    """{G, F}: G a PF of monomials () and (nu,) (Sym2 per monomial via sym2_of), F a PF of degree <= 2"""
    tot = np.zeros(35, dtype=complex)
    for mG, terms in G.d.items():
        if not terms:
            continue
        tot += canon_bracket3(sym2_of(mG), mG, F, t1, u1, t2, u2, p)
    return tot


def canon_pf3(F, t1, u1, t2, u2, p):
    """canonical data (35) of a PF of degree <= 2 (w2dens.canon_vec padded)"""
    v = np.zeros(35, dtype=complex)
    v[:15] = np.array(D.canon_vec(F, t1, u1, t2, u2, p))
    return v
