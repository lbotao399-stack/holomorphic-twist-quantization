"""Stage 1(b): split the free twisted complex at xi=(1,0) into a minimal part
and contractible unit pairs, by the homological perturbation lemma."""
import sympy as sp
from models import chiral, vector, matrices, xi1, xi2
from bvlin import Q
from linalg import block_inverse, zero

w1, w2, v1, v2 = WV = sp.symbols("w1 w2 v1 v2")
I = sp.I
# w = sigmabar.q applied to xi=(1,0);  q^2 = w1 v1 + w2 v2
TO_WV = {Q[2]: -(w1 + v1) / 2, Q[3]: (w1 - v1) / (2 * I),
         Q[0]: -(w2 + v2) / 2, Q[1]: I * (w2 - v2) / 2}
QSQ = w1 * v1 + w2 * v2
NEG = {s: -s for s in WV}


def ex(Mx):
    return Mx.applyfunc(sp.expand)


def load(model):
    """twisted differential M and physical-gauge G in (w,v) variables"""
    Mp, Mm, par, tdeg, names, Om = matrices(model)
    n = Mp.shape[0]; nf = n // 2
    M0 = Mp.subs({xi1: 0, xi2: 0})
    H = M0[:nf, nf:]
    Gam = (sum(q**2 for q in Q) * block_inverse(H)).applyfunc(sp.cancel)
    G = sp.zeros(n, n); G[nf:, :nf] = Gam
    tw = {xi1: 1, xi2: 0}
    M = ex(Mp.subs(tw).subs(TO_WV, simultaneous=True))
    G = ex(G.subs(TO_WV, simultaneous=True))
    return dict(M=M, G=G, par=par, tdeg=tdeg, names=names, Om=Om, n=n, nf=nf)


def split(d):
    M, n, tdeg, Om = d["M"], d["n"], d["tdeg"], d["Om"]
    Mc = M.subs({s: 0 for s in WV})
    delta = ex(M - Mc)
    h = Mc.pinv().applyfunc(sp.nsimplify)
    pi0 = ex(sp.eye(n) - Mc * h - h * Mc)
    # A = sum_k (-delta h)^k delta
    A, term, k = sp.zeros(n, n), delta, 0
    while not zero(term):
        A = ex(A + term)
        term = ex(-delta * h * term)
        k += 1
        assert k < 12, "perturbation series does not terminate"
    Pi = ex((sp.eye(n) - h * A) * pi0 * (sp.eye(n) - A * h))
    hp = ex(h - h * A * h)
    # graded basis of H = Im pi0
    cols = pi0.columnspace()
    cols.sort(key=lambda c: min(tdeg[i] for i in range(n) if c[i] != 0))
    iota = sp.Matrix.hstack(*cols)
    pi = ex(iota.pinv() * pi0)
    iotap = ex((sp.eye(n) - h * A) * iota)
    pip = ex(pi * (sp.eye(n) - A * h))
    DH = ex(pi * A * iota)
    hdeg = [min(tdeg[i] for i in range(n) if c[i] != 0) for c in cols]
    d.update(Mc=Mc, h=h, pi0=pi0, A=A, Pi=Pi, hp=hp, iota=iota, pi=pi, iotap=iotap,
             pip=pip, DH=DH, hdeg=hdeg, nterms=k)
    return d


def split_checks(d):
    M, n, Om = d["M"], d["n"], d["Om"]
    h, Mc, hp, Pi, DH = d["h"], d["Mc"], d["hp"], d["Pi"], d["DH"]
    iotap, pip = d["iotap"], d["pip"]
    P = sp.diag(*[(-1) ** p for p in d["par"]])
    r = {}
    r["rank of minimal part"] = DH.shape[0]
    r["perturbation series terms"] = d["nterms"]
    r["h: M0 h M0 = M0, h M0 h = h, h^2 = 0"] = zero(Mc*h*Mc - Mc) and zero(h*Mc*h - h) and zero(h*h)
    r["M h' + h' M = 1 - Pi"] = zero(M*hp + hp*M - sp.eye(n) + Pi)
    r["Pi^2 = Pi, [M,Pi] = 0"] = zero(Pi*Pi - Pi) and zero(M*Pi - Pi*M)
    r["h'^2 = 0, h' Pi = Pi h' = 0"] = zero(hp*hp) and zero(hp*Pi) and zero(Pi*hp)
    r["M iota' = iota' D_H, pi' M = D_H pi', pi' iota' = 1"] = (
        zero(M*iotap - iotap*DH) and zero(pip*M - DH*pip) and zero(pip*iotap - sp.eye(DH.shape[0])))
    r["iota' pi' = Pi"] = zero(iotap*pip - Pi)
    hm = hp.subs(NEG, simultaneous=True); Pim = Pi.subs(NEG, simultaneous=True)
    r["h' adjoint sign (physical G has '-')"] = ("-" if zero(hp.T*Om + P*Om*hm) else
                                                 "+" if zero(hp.T*Om - P*Om*hm) else "neither")
    r["Pi self-adjoint for the BV pairing"] = zero(Pi.T*Om - Om*Pim)
    OmH = ex(iotap.T * Om * iotap.subs(NEG, simultaneous=True))
    r["induced pairing on minimal part is constant"] = all(e.free_symbols.isdisjoint(set(WV)) for e in OmH)
    r["induced pairing nondegenerate"] = OmH.det() != 0
    d["OmH"] = OmH
    syms = set().union(*[e.free_symbols for e in DH]) if any(e != 0 for e in DH) else set()
    r["D_H depends only on"] = sorted(str(s) for s in syms)
    r["D_H max polynomial order"] = max((sp.Poly(e, *WV).total_degree() for e in DH if e != 0), default=0)
    return r


def models():
    ch = chiral()
    k2 = sp.Symbol("k2")
    ch.S = {k: sp.expand(c.subs(k2, 1)) for k, c in ch.S.items()}
    return {"chiral": ch, "vector": vector(kappa=sp.I, bg=0)}
