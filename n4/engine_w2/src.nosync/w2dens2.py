"""Lane W2 session 2, item (b): brackets of two position-dependent two-leg functionals (density calculus of w2dens).

{x^nu G, F} for G translation invariant WITHOUT derivatives on antifields (true for every S^(1)(xi)-type piece T1..T4, T1 o j,
s0, u0, the sector parts S^V, S^perp, N o j): delta_{x^nu G} phi(y) = y^nu (delta_G phi)(y) exactly (G's density has no derivative
on the contracted antifield, so no derivative hits x^nu); the derivatives of F on the transformed leg act on the product:
    blk(d)(y^nu h) = y^nu blk(d) h + (d blk / d(d_nu)) h,   d blk/d(d_nu) <-> -i d blk/d k_nu .
Hence (leg by leg, symbols of G as in w2dens.brd):
    {x^nu G, F} = sum_legs [ x^nu (sym_G^T blk) + (sym_G^T (-i d_{k_leg,nu} blk)) ],
monomials of F kept (the first term gains x^nu).  The momentum derivative of a block is exact (5-point stencil, blocks are
polynomials of degree <= 4).  {F, x^nu G} = s(|F|,|G|) {x^nu G, F}.  Gate: F translation invariant, both orders agree."""
import numpy as np
import w2dens as D
OFF, DIM, PAR, SLOTS = D.OFF, D.DIM, D.PAR, D.SLOTS
TV = D.TV
W1 = D.W1


def _dblk(blk, leg, nu):
    E = np.eye(4)
    def f(k1, k2, blk=blk, leg=leg, nu=nu):
        k1 = np.asarray(k1, dtype=complex); k2 = np.asarray(k2, dtype=complex)
        acc = 0
        for c, t in zip(W1, TV):
            if c == 0:
                continue
            if leg == 1:
                acc = acc + c * blk(k1 + t * E[nu], k2)
            else:
                acc = acc + c * blk(k1, k2 + t * E[nu])
        return -1j * acc
    return f


def brd_x(gp, pg, nu, F):
    """{x^nu G, F} as a PF (G: translation invariant, symbol gp, parity pg, no antifield derivatives)"""
    out = D.PF()
    sign_fn = lambda s1: (-1) ** ((pg + 1) * PAR[s1])
    for mono, terms in F.d.items():
        for (s1, s2, blk) in terms:
            d1 = _dblk(blk, 1, nu); d2 = _dblk(blk, 2, nu)
            for sp_ in SLOTS:
                def b1(k1, k2, s1=s1, sp_=sp_, blk=blk):
                    M = gp(k1)[OFF[s1]:OFF[s1] + DIM[s1], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                    return M.T @ blk(k1, k2)
                def c1(k1, k2, s1=s1, sp_=sp_, d1=d1):
                    M = gp(k1)[OFF[s1]:OFF[s1] + DIM[s1], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                    return M.T @ d1(k1, k2)
                out.add(tuple(sorted(mono + (nu,))), sp_, s2, b1)
                out.add(mono, sp_, s2, c1)
                sg = sign_fn(s1)
                def b2(k1, k2, s2=s2, sp_=sp_, blk=blk, sg=sg):
                    M = gp(k2)[OFF[s2]:OFF[s2] + DIM[s2], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                    return sg * (blk(k1, k2) @ M)
                def c2(k1, k2, s2=s2, sp_=sp_, d2=d2, sg=sg):
                    M = gp(k2)[OFF[s2]:OFF[s2] + DIM[s2], OFF[sp_]:OFF[sp_] + DIM[sp_]]
                    return sg * (d2(k1, k2) @ M)
                out.add(tuple(sorted(mono + (nu,))), s1, sp_, b2)
                out.add(mono, s1, sp_, c2)
    return D.prune(out)
