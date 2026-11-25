"""Stage 1(b,c): minimal part = Dolbeault (+) Dolbeault; split gauge fixing;
square-zero paths of gauge fixing operators from the physical gauge to it."""
import json, time, sympy as sp
from split import *

log = {}
s = sp.Symbol("s")


def divisible(Mx):
    return all(sp.div(sp.expand(e), QSQ, *WV)[1] == 0 for e in Mx)


def quotient(Mx):
    return Mx.applyfunc(lambda e: sp.div(sp.expand(e), QSQ, *WV)[0])


def order(Mx):
    return max((sp.Poly(e, *WV).total_degree() for e in Mx if e != 0), default=0)


def koszul_test(d):
    """D_H = w1 A1 + w2 A2: is H a free rank-2 module over the exterior algebra on A1, A2?"""
    DH, hdeg = d["DH"], d["hdeg"]
    A1 = DH.subs({w1: 1, w2: 0}); A2 = DH.subs({w1: 0, w2: 1})
    if not (zero(DH - w1*A1 - w2*A2) and zero(A1*A1) and zero(A2*A2) and zero(A1*A2 + A2*A1)):
        return False
    r = DH.shape[0]
    e = lambda k: sp.Matrix([1 if i == k else 0 for i in range(r)])
    g = e(hdeg.index(-2))
    span1 = [g, A1*g, A2*g, A1*A2*g]
    for k in [i for i, dg in enumerate(hdeg) if dg == -1]:
        gp = e(k)
        if sp.Matrix.hstack(*(span1 + [gp, A1*gp, A2*gp, A1*A2*gp])).rank() == r:
            return True
    return False


def hol_gauge_space(d):
    """all G = v1 B1 + v2 B2 on the minimal part with [D_H,G]=q^2, G^2=0, self-adjoint"""
    DH, hdeg, OmH = d["DH"], d["hdeg"], d["OmH"]
    r = DH.shape[0]
    unk, B = [], [sp.zeros(r, r), sp.zeros(r, r)]
    for k in range(2):
        for i in range(r):
            for j in range(r):
                if hdeg[i] == hdeg[j] - 1:
                    B[k][i, j] = sp.Symbol(f"b{k}_{i}_{j}"); unk.append(B[k][i, j])
    GH = v1*B[0] + v2*B[1]
    PH = sp.diag(*[(-1) ** (dg % 2) for dg in hdeg])
    eqs = []
    for e_ in list(ex(DH*GH + GH*DH - QSQ*sp.eye(r))) + list(ex(GH.T*OmH + PH*OmH*GH.subs(NEG, simultaneous=True))):
        if e_ != 0:
            eqs += sp.Poly(e_, *WV).coeffs()
    sol = sp.solve(eqs, unk, dict=True)
    assert len(sol) == 1
    GHs = ex(GH.subs(sol[0]))
    free = sorted(GHs.free_symbols - set(WV), key=str)
    return GHs, free


def gf_ok(Gx, d):
    M, n, Om = d["M"], d["n"], d["Om"]
    P = sp.diag(*[(-1) ** p for p in d["par"]])
    return (zero(Gx*Gx) and zero(M*Gx + Gx*M - QSQ*sp.eye(n))
            and zero(Gx.T*Om + P*Om*Gx.subs(NEG, simultaneous=True))
            and all(Gx[i, j] == 0 or d["tdeg"][i] == d["tdeg"][j] - 1 for i in range(n) for j in range(n)))


def run(name, m):
    t = time.time()
    d = split(load(m))
    r = split_checks(d)
    M, G0, n = d["M"], d["G"], d["n"]
    Pi = d["Pi"]; Pb = sp.eye(n) - Pi
    r["minimal part is Koszul (+) Koszul in (w1,w2)"] = koszul_test(d)
    r["contracting homotopy h' of acyclic part: order in q"] = order(d["hp"])

    # physical gauge fixing compressed to the minimal part
    a = ex(d["pip"]*G0*d["iotap"])
    GHs, free = hol_gauge_space(d)
    r["solutions for a holomorphic gauge on H: free parameters"] = len(free)
    eqs = []
    for e_ in ex(GHs - a):
        if e_ != 0:
            eqs += sp.Poly(e_, *WV).coeffs()
    r["pi' G_phys iota' is one of them (so it is dbar^*)"] = bool(sp.solve(eqs, free, dict=True)) if eqs else True
    r["pi' G_phys iota': linear in v only, square zero"] = (order(a) == 1 and zero(a*a)
                                                              and a.free_symbols <= {v1, v2})
    G1 = ex(d["iotap"]*a*d["pip"] + QSQ*d["hp"])          # split gauge fixing
    Gm = ex(Pi*G0*Pi + Pb*G0*Pb)                          # block-diagonal part of G_phys
    r["G_phys is a gauge fixing operator"] = gf_ok(G0, d)
    r["G_mid (block-diagonal part of G_phys) is a gauge fixing operator"] = gf_ok(Gm, d)
    r["G_split = dbar^* (+) q^2 h' is a gauge fixing operator"] = gf_ok(G1, d)
    r["orders in q (G_phys, G_mid, G_split)"] = f"{order(G0)}, {order(Gm)}, {order(G1)}"
    z0 = {x: 0 for x in WV}
    r["rank at q=0 (G_phys, G_mid, G_split)"] = f"{G0.subs(z0).rank()}, {Gm.subs(z0).rank()}, {G1.subs(z0).rank()}"
    r["G_phys mixes minimal and acyclic parts"] = not zero(G0 - Gm)

    def leg(Ga, Gb):
        N = ex(Ga*Gb + Gb*Ga)
        if zero(N):
            return "anticommute: straight line is a square-zero path", True
        if divisible(ex(N*M)):
            return "N != 0 but q^2 | N M: quadratic path polynomial", True
        return "N != 0 and q^2 does not divide N M: no canonical path", False

    r["direct G_phys -> G_split"] = leg(G0, G1)[0]
    r["leg 1: G_phys -> G_mid"] = leg(G0, Gm)[0]
    r["leg 2: G_mid -> G_split"] = leg(Gm, G1)[0]
    ok = True
    for Ga, Gb in [(G0, Gm), (Gm, G1)]:
        ok = ok and gf_ok(ex((1 - s)*Ga + s*Gb), d)
    r["both legs: (1-s)G + sG' is a gauge fixing operator for all s"] = ok

    log[name] = {k: (v if isinstance(v, (bool, int, str)) else str(v)) for k, v in r.items()}
    print(f"\n== {name}  ({time.time()-t:.1f}s)")
    for k, v in log[name].items():
        print(f"   {k:66s} {v}")
    print("   minimal generators (twisted degree : leading coordinate):")
    gens = []
    for k in range(a.shape[0]):
        col = d["iota"][:, k]
        txt = " + ".join(f"({col[i]})*{d['names'][i]}" for i in range(n) if col[i] != 0)
        gens.append(f"{d['hdeg'][k]} : {txt}")
        print("      ", gens[-1])
    log[name]["minimal generators"] = gens
    return d


if __name__ == "__main__":
    for name, m in models().items():
        run(name, m)
    json.dump(log, open("check_bc.json", "w"), indent=1)
