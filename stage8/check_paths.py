"""Stage 8, H2: the paths of gauge fixing operators as families over Omega^*([0,1]).

For each leg  G_a -> G_b  of  G_xi -> G_mid -> G_split  (twisted complexes, xi0=(1,0)):
  P1  G_t = (1-t) G_a + t G_b  squares to zero and [M, G_t] = q^2 for all t
  P2  [M, dG] = 0,  dG^2 = 0,  G_t dG = G_a dG          (dG = G_b - G_a)
  P3  [M, G_a dG] = q^2 dG       (the dt-component of the propagator is a primitive)
  P4  adjointness: G_t as G_xi; the even operator G_a dG obeys X^T Om = Om X(-q)
  P5  homogeneity: weights on the coordinates for which M, G_xi have weight 1;
      then G_mid, G_split have weight 1, h' weight -1, Pi weight 0
All identities are exact, symbolic in the momenta (w, v) and in t.
"""
import sys, os, json
OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(OUT, "..", "stage3"))
import sympy as sp
from setup3 import split_data, ex, QSQ
from split import WV, NEG

t = sp.Symbol("t")


def zero(X):
    return all(sp.expand(e) == 0 for e in X)


def adj_sign(X, Om, P):
    Xm = X.subs(NEG, simultaneous=True)
    if zero(X.T * Om + P * Om * Xm):
        return "-"
    if zero(X.T * Om - P * Om * Xm):
        return "+"
    return "neither"


def adj_even(X, Om):
    """for an even operator: X^T Om = s Om X(-q)"""
    Xm = X.subs(NEG, simultaneous=True)
    if zero(X.T * Om - Om * Xm):
        return "+"
    if zero(X.T * Om + Om * Xm):
        return "-"
    return "neither"


def hom_degree(e):
    """degree of a homogeneous polynomial entry, None if not homogeneous"""
    degs = {sum(m) for m in sp.Poly(sp.expand(e), *WV).monoms()}
    return degs.pop() if len(degs) == 1 else None


def weight_eqs(X, om, c):
    eqs = []
    for i in range(X.shape[0]):
        for j in range(X.shape[1]):
            if sp.expand(X[i, j]) != 0:
                dg = hom_degree(X[i, j])
                if dg is None:
                    return None
                eqs.append(sp.Eq(om[i] - om[j] + dg, c))
    return eqs


def is_hom(X, om, c):
    for i in range(X.shape[0]):
        for j in range(X.shape[1]):
            if sp.expand(X[i, j]) != 0:
                dg = hom_degree(X[i, j])
                if dg is None or sp.simplify(om[i] - om[j] + dg - c) != 0:
                    return False
    return True


res = {}
for name in ("chiral", "vector"):
    d = split_data(name)
    n, M, Om = d["n"], d["M"], d["Om"]
    P = sp.diag(*[(-1) ** p for p in d["par"]])
    one = sp.eye(n)
    Pi, hp = d["Pi"], d["hp"]
    G0 = d["G0"]
    Gmid = ex(Pi * G0 * Pi + (one - Pi) * G0 * (one - Pi))
    Gs = d["Gsplit"]
    r = {}
    s0 = adj_sign(G0, Om, P)
    for leg, (Ga, Gb) in {"G_xi -> G_mid": (G0, Gmid), "G_mid -> G_split": (Gmid, Gs)}.items():
        dG = ex(Gb - Ga)
        Gt = ex((1 - t) * Ga + t * Gb)
        W = ex(Ga * dG)
        r[leg] = {
            "P1 G_t^2 = 0": zero(Gt * Gt),
            "P1 [M,G_t] = q^2": zero(M * Gt + Gt * M - QSQ * one),
            "P2 [M,dG] = 0": zero(M * dG + dG * M),
            "P2 dG^2 = 0": zero(dG * dG),
            "P2 G_t dG = G_a dG": zero(Gt * dG - W),
            "P3 [M, G_a dG] = q^2 dG": zero(M * W - W * M - QSQ * dG),
            "P4 adjoint sign of G_t (as G_xi: %s)" % s0: adj_sign(Gt, Om, P),
            "P4 G_a dG (even): X^T Om = s Om X(-q), s": adj_even(W, Om),
            "dG = 0": zero(dG),
        }
    # P5 homogeneity
    om = sp.symbols("om0:%d" % n)
    eqs = weight_eqs(M, om, 1) + weight_eqs(G0, om, 1)
    sol = sp.linsolve(eqs, om)
    ok = sol != sp.EmptySet
    r["P5 weights exist for M, G_xi"] = bool(ok)
    if ok:
        vec = list(sol)[0]
        free = set().union(*[e.free_symbols for e in vec])
        w = [e.subs({f: 0 for f in free}) for e in vec]
        r["P5 number of free weight parameters"] = len(free)
        r["P5 G_mid weight 1"] = is_hom(Gmid, w, 1)
        r["P5 G_split weight 1"] = is_hom(Gs, w, 1)
        r["P5 h' weight -1"] = is_hom(hp, w, -1)
        r["P5 Pi weight 0"] = is_hom(Pi, w, 0)
    res[name] = r
    print(name)
    for k, v in r.items():
        print("  ", k, ":", v)

json.dump(res, open(os.path.join(OUT, "check_paths.json"), "w"), indent=1, default=str)
