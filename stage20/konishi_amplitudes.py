"""Stage 20: the amplitude of each of the four graphs of Q_1 tr(psi_+ D_{+(a}D_{+b)} phib), in closed form.

Triangle: O --e1-- I1 --e2-- I2 --e3-- O, letter psi on e1, letter phib (with the derivatives) on e3, outgoing c with
momentum k at I1 and k' at I2.  Fan notation of stage 16 with n = 1: spokes q0 (= e1), q1 (= e3), chain r1 (= e2),
q0 = a0 k + b0 k',  q1 = a1 k + b1 k',  a0 + a1 = b0 + b1 = 1,  barycentric coordinates (a1, b0, m1 = 1 - a1 - b0).

Checked here:
 (1) Kirchhoff inverse t0 = tau/b0, t1 = tau/a1, u1 = tau m1/(a1 b0); with the marked line at t = L the region
     {marked t largest} is the kite where the matching barycentric coordinate is largest, and the integrand
     N_m dt dt / U^2 is exactly d a1 d b0 there (N_e1 = a1, N_e3 = b0, N_e2 = m1);
 (2) graph by graph, the engine's class (diagrams_psi_DDphib.json) equals  -1/2 eps(k,k') int_kite (q1)_a (q1)_b,
     A1 and A2 each half of the kite of e1;
 (3) the same for the operator without derivatives, tr(psi phib) (the Konishi anomaly, Q_1 -> lambda-bar lambda-bar),
     by running the engine graphs again;
 (4) the physical output of each graph as gauge-covariant words in lambda-bar (stage 16 map), and their sum = table.
"""
import sys, os, json, math, itertools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage16"))
from physical_Q import to_hol, to_phys, show, op, Qn, qv, eps
sys.path.insert(0, os.path.join(HERE, "..", "stage15"))
from qn import chain
OUTDIR = HERE

a1, b0, L, tau = sp.symbols("a1 b0 L tau", positive=True)
m1 = 1 - a1 - b0
A0, B1 = 1 - a1, 1 - b0
KITES = {"e1": [(1, 0), (sp.Rational(1, 2), sp.Rational(1, 2)), (sp.Rational(1, 3), sp.Rational(1, 3)), (sp.Rational(1, 2), 0)],
         "e3": [(0, 1), (sp.Rational(1, 2), sp.Rational(1, 2)), (sp.Rational(1, 3), sp.Rational(1, 3)), (0, sp.Rational(1, 2))],
         "e2": [(0, 0), (sp.Rational(1, 2), 0), (sp.Rational(1, 3), sp.Rational(1, 3)), (0, sp.Rational(1, 2))]}
TRI = [(0, 0), (1, 0), (0, 1)]
G3 = (sp.Rational(1, 3), sp.Rational(1, 3))
# marked line at the BOTTOM of the Schwinger range (engine of stage 12: marked edge exp(-eps k^2) - 1, i.e. t_m < eps <
# the others): the graph is the region where its barycentric coordinate is SMALLEST, the triangle (centroid, opposite edge)
SMALL = {"e1": [(0, 0), (0, 1), G3], "e3": [(0, 0), (1, 0), G3], "e2": [(1, 0), (0, 1), G3]}


def tri_int(f, P, Q, R):
    """exact integral of a polynomial f(a1, b0) over the triangle PQR"""
    u, v = sp.symbols("u v")
    sub = {a1: P[0] + u * (Q[0] - P[0]) + v * (R[0] - P[0]), b0: P[1] + u * (Q[1] - P[1]) + v * (R[1] - P[1])}
    jac = abs((Q[0] - P[0]) * (R[1] - P[1]) - (R[0] - P[0]) * (Q[1] - P[1]))
    g = sp.Poly(sp.expand(f.subs(sub, simultaneous=True)), u, v)
    return sp.expand(jac * sum(cf * sp.Rational(math.factorial(i) * math.factorial(j), math.factorial(i + j + 2))
                               for (i, j), cf in g.terms()))


def region_int(f, key, kind="small"):
    if key == "all":
        return tri_int(f, *TRI)
    if kind == "small":
        return tri_int(f, *SMALL[key])
    P = KITES[key]
    return sp.expand(tri_int(f, P[0], P[1], P[2]) + tri_int(f, P[0], P[2], P[3]))


if __name__ == "__main__":
    log = {}
    # (1) Kirchhoff map and the measure
    t0, t1, u1 = tau / b0, tau / a1, tau * m1 / (a1 * b0)
    U = sp.simplify(t0 + t1 + u1)
    meas = {}
    for key, (tm, N, others) in {"e1": (t0, a1, (t1, u1)), "e3": (t1, b0, (t0, u1)), "e2": (u1, m1, (t0, t1))}.items():
        ts = sp.solve(sp.Eq(tm, L), tau)[0]
        o1, o2 = [sp.simplify(x.subs(tau, ts)) for x in others]
        J = sp.Matrix([[sp.diff(o1, a1), sp.diff(o1, b0)], [sp.diff(o2, a1), sp.diff(o2, b0)]]).det()
        meas[key] = sp.simplify(N * sp.Abs(J) / (U.subs(tau, ts)) ** 2)
    log["(1) U"] = str(U)
    log["(1) N_m |d(t,t)/d(a1,b0)| / U^2 on the slice t_m = L (should be 1)"] = {k: str(v) for k, v in meas.items()}
    largest = {}
    import random
    random.seed(1)
    ok = True
    for _ in range(400):
        x, y = sp.Rational(random.randint(1, 997), 1000), sp.Rational(random.randint(1, 997), 1000)
        if x + y >= 1:
            continue
        vals = {"e1": t0.subs({a1: x, b0: y, tau: 1}), "e3": t1.subs({a1: x, b0: y, tau: 1}), "e2": u1.subs({a1: x, b0: y, tau: 1})}
        bary = {"e1": x, "e3": y, "e2": 1 - x - y}
        ok = ok and max(vals, key=vals.get) == max(bary, key=bary.get) and min(vals, key=vals.get) == min(bary, key=bary.get)
    log["(1) largest (smallest) Schwinger time = largest (smallest) barycentric coordinate, 400 random points"] = ok
    # (2) the engine's per-graph classes against the kite integrals
    eng = json.load(open(os.path.join(HERE, "diagrams_psi_DDphib.json")))
    k0, k1, kp0, kp1 = sp.symbols("b0 b1 c0 c1")                      # engine names: b = k, c = k'
    epskk = k0 * kp1 - k1 * kp0
    q1 = (a1 * k0 + B1 * kp0, a1 * k1 + B1 * kp1)
    pats = {"D_1 D_1 (k=0,0)": (0, 0), "D_1 D_2 (k=0,1)": (0, 1), "D_2 D_2 (k=1,1)": (1, 1)}
    name = {("e1", "psi+ [psi,c]"): "A1", ("e1", "Fb+ [Fb,c]"): "A2", ("e2", "psib+ [psib,c]"): "B", ("e3", "psib+ [psib,c]"): "C"}
    res2 = {}
    for lab, (i, j) in pats.items():
        f = sp.expand(q1[i] * q1[j])
        tot_k = sp.expand(-sp.Rational(1, 2) * epskk * region_int(f, "all"))
        hol = sp.sympify(eng[lab]["holomorphic class"]["c(x1) c(x2) R(x0)"])
        row = {"total = -1/2 eps int_triangle": sp.expand(hol - tot_k) == 0}
        for g in eng[lab]["non-zero graphs"]:
            gname = name[(g["marked edge"], g["vertex I1"])]
            kite = {"A1": "e1", "A2": "e1", "B": "e2", "C": "e3"}[gname]
            w = sp.Rational(1, 2) if gname in ("A1", "A2") else 1
            pred = sp.expand(-sp.Rational(1, 2) * w * epskk * region_int(f, kite))
            row[gname] = sp.expand(sp.sympify(g["class"]) - pred) == 0
        res2[lab] = row
    log["(2) engine class of each graph = -1/2 eps(k,k') x (1/2 for A1, A2) x int over its centroid triangle"] = res2
    # shares of the three kites for the monomials of (q1)_0^2
    f = sp.expand(q1[0] ** 2)
    P = sp.Poly(f, k0, kp0)
    shares = {}
    for kind in ("small", "kite"):
        for key in ("e1", "e2", "e3"):
            shares[f"{kind} {key}"] = {str(m): str(sp.nsimplify(region_int(c, key, kind) / region_int(c, "all")))
                                       for m, c in sp.Poly(f, k0, kp0).as_dict().items()
                                       for c in [sp.Poly(f, k0, kp0).as_dict()[m] * 0 + sp.Poly(f, k0, kp0).coeff_monomial(m)]}
    log["(2) share of each region in the monomials of (q1)_0^2 (small = engine convention; kite = marked line at the top, t_m = L)"] = shares
    log["(2) kite areas / triangle area"] = {k: str(region_int(sp.Integer(1), k) / region_int(sp.Integer(1), "all")) for k in KITES}
    # (4) physical outputs per graph, via the stage-16 map
    def Q1_region(state, region, weight=1):
        out = {}
        for word, F in state.items():
            rules = chain(list(word[:2]))
            k, kp = qv(0), qv(1)
            sub = {qv(0)[0]: A0 * k[0] + b0 * kp[0], qv(0)[1]: A0 * k[1] + b0 * kp[1],
                   qv(1)[0]: a1 * k[0] + B1 * kp[0], qv(1)[1]: a1 * k[1] + B1 * kp[1]}
            G = sp.expand(sp.sympify(F).xreplace(sub) * eps(k, kp))
            G = region_int(G, region) * weight
            for (E1, E2), cf in rules.items():
                key = (E1, E2) + tuple(word[2:])
                out[key] = sp.expand(out.get(key, 0) + cf * G)
        return {k_: v for k_, v in out.items() if v != 0}
    phys = {}
    cases = {"tr(psi phib)  [Konishi anomaly]": op(("psi", "phib")),
             "tr(psi D1^2 phib)": op(("psi", "phib"), {1: (2, 0)}),
             "tr(psi D1 D2 phib)": op(("psi", "phib"), {1: (1, 1)}),
             "tr(psi D2^2 phib)": op(("psi", "phib"), {1: (0, 2)})}
    for cname, st in cases.items():
        h = to_hol(st)
        ref = Qn(h, 1)
        per = {"A1": Q1_region(h, "e1", sp.Rational(1, 2)), "A2": Q1_region(h, "e1", sp.Rational(1, 2)),
               "B": Q1_region(h, "e2"), "C": Q1_region(h, "e3")}
        summ = {}
        for v in per.values():
            for k_, x in v.items():
                summ[k_] = sp.expand(summ.get(k_, 0) + x)
        same = all(sp.expand(summ.get(k_, 0) - ref.get(k_, 0)) == 0 for k_ in set(summ) | set(ref))
        phys[cname] = {"sum of the four graphs = Q_1 (stage 15/16)": same,
                       "total": show(to_phys(ref)),
                       **{g: show(to_phys(v)) for g, v in per.items()}}
    log["(4) physical output of each graph (units kappa = g^2 N/16 pi^2)"] = phys
    print(json.dumps(log, indent=1, default=str)[:6000], flush=True)
    json.dump(log, open(os.path.join(OUTDIR, "konishi_amplitudes.json"), "w"), indent=1, default=str)
