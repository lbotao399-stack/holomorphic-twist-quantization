"""Stage 1(a): gauge-fixing identities for the free twisted complexes."""
import json, time, sympy as sp
from models import chiral, vector, matrices, xi1, xi2
from bvlin import Q
from linalg import block_inverse, zero, is_poly_matrix

q2 = sum(q**2 for q in Q)
neg = {q: -q for q in Q}
log = {}


def gauge_data(m):
    Mp, Mm, par, tdeg, names, Om = matrices(m)
    n = Mp.shape[0]; nf = n // 2
    M0 = Mp.subs({xi1: 0, xi2: 0})
    Ms = (Mp - M0).applyfunc(sp.expand)
    H = M0[:nf, nf:]
    Gam = (q2 * block_inverse(H)).applyfunc(sp.cancel)
    G = sp.zeros(n, n)
    G[nf:, :nf] = Gam
    return dict(M=Mp, M0=M0, Ms=Ms, G=G, Gam=Gam, par=par, tdeg=tdeg, names=names, Om=Om, n=n, nf=nf)


def acomm(A, B):
    return (A * B + B * A).applyfunc(sp.expand)


def report(label, d):
    n = d["n"]; G, M, M0, Ms, Om = d["G"], d["M"], d["M0"], d["Ms"], d["Om"]
    P = sp.diag(*[(-1) ** p for p in d["par"]])
    r = {}
    r["G polynomial"] = is_poly_matrix(G, Q)
    if r["G polynomial"]:
        Gp = G.applyfunc(sp.expand)
        r["max order of G"] = max(sp.Poly(e, *Q).total_degree() for e in Gp if e != 0)
        r["G^2 = 0"] = zero(Gp * Gp)
        r["[D_BV, G] = q^2"] = zero(acomm(M0, Gp) - q2 * sp.eye(n))
        r["[Q_s, G] = 0"] = zero(acomm(Ms, Gp))
        r["[D_BV + Q_s, G] = q^2"] = zero(acomm(M, Gp) - q2 * sp.eye(n))
        # adjointness w.r.t. the BV pairing between the +q and -q modes
        Mm = M.subs(neg, simultaneous=True); Gm = Gp.subs(neg, simultaneous=True)
        r["D is a derivation of the bracket"] = zero(M.T * Om - P * Om * Mm)
        r["G adjoint sign"] = ("+" if zero(Gp.T * Om - P * Om * Gm) else
                               "-" if zero(Gp.T * Om + P * Om * Gm) else "neither")
        r["G degree -1"] = all(Gp[i, j] == 0 or d["tdeg"][i] == d["tdeg"][j] - 1
                                for i in range(n) for j in range(n))
    r["twist enters gauge-fixed Hessian"] = not zero(Ms[:d["nf"], d["nf"]:])
    log[label] = {k: (v if isinstance(v, (bool, int, str)) else str(v)) for k, v in r.items()}
    print(f"\n== {label}")
    for k, v in log[label].items():
        print(f"   {k:38s} {v}")
    return r


t0 = time.time()
ch = chiral(audit_cme=True)
print("chiral multiplet coefficients solved from CME:", ch.coeffs)
dch = gauge_data(ch)
report("chiral multiplet, G = q^2 H^-1", dch)

vs = vector(kappa=sp.I, bg=0, audit_cme=True)
print("\nvector multiplet coefficients solved from CME:", vs.coeffs)
dvs = gauge_data(vs)
report("vector, half-susy gauge  Psi = c'(d.V + i D)", dvs)

vl = vector(gauge="lorenz", bg=1)
dvl = gauge_data(vl)
report("vector, Lorenz-Feynman  Psi = c'(d.V - B/2)", dvl)

# one-parameter family kappa = i s : which bg(s) keeps q^2 H^-1 polynomial?
s, bg = sp.symbols("s bg")
vf = vector(kappa=sp.I * s, bg=bg)
Mp, *_ = matrices(vf)
nf = Mp.shape[0] // 2
H = Mp.subs({xi1: 0, xi2: 0})[:nf, nf:]
Gam = (q2 * block_inverse(H)).applyfunc(sp.cancel)
conds = set()
for e in Gam:
    num, den = sp.fraction(sp.cancel(e))
    if den.free_symbols & set(Q):
        rem = sp.rem(sp.expand(num), sp.expand(q2), *Q)
        for cf in sp.Poly(rem, *Q).coeffs():
            conds.add(sp.factor(cf))
sol = sp.solve(list(conds), bg, dict=True)
log["family kappa = i s"] = {"polynomial iff": str(sol)}
print("\n== family Psi_s = c'(d.V + i s D - bg/2 B): polynomial iff", sol)

# dressing identity: U = 1 - C G Q_s intertwines (D_BV + kappa_L Q_s) and (D_BV + Q_s)
C = sp.Symbol("C")            # C = (1 - exp(-L q^2))/q^2 ,  kappa_L = 1 - q^2 C
for label, d in [("chiral", dch), ("vector half-susy", dvs)]:
    n = d["n"]; G = d["G"].applyfunc(sp.expand); M0, Ms = d["M0"], d["Ms"]
    U = sp.eye(n) - C * G * Ms
    Uinv = sp.eye(n) + C * G * Ms
    lhs = (M0 + Ms) * U
    rhs = U * (M0 + (1 - q2 * C) * Ms)
    ok = zero(lhs - rhs) and zero(U * Uinv - sp.eye(n)) and zero(G * Ms * G * Ms)
    log[f"dressing identity ({label})"] = ok
    print(f"== dressing identity ({label}): (D+Q_s) U = U (D + kappa_L Q_s), U^-1 = 1 + C G Q_s :", ok)

json.dump(log, open("check_a.json", "w"), indent=1)
print(f"\n{time.time()-t0:.1f}s")
