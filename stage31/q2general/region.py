#!/usr/bin/env python3
"""Stage 31 / q2general: the two-loop cell R_2, its output points and exact moments.

(1) The published current-division coordinates (arXiv:2611.24160, (2.8)-(2.10) at n = 2, Theorem 2.x (i)):
      0 < r_1, r_2 < 1,  r_3, r_4 > 0, r_3 + r_4 < 1,  density r_1 r_2 r_4,
      x_1 = (1-r_1) z_1 + r_1 (1-r_3) [(1-r_2) z_1 + r_2 z_2] + r_1 r_3 z_3,
      x_3 = r_4 [(1-r_2) z_1 + r_2 z_2] + (1-r_4) z_3.
    Writing x_1 = sum_r alpha_r z_{r+1}, x_3 = sum_r beta_r z_{r+1}, we check that r -> (alpha, beta) maps the cell
    onto R_2 = {alpha, beta in Delta^2 : alpha_0/beta_0 >= alpha_1/beta_1 >= alpha_2/beta_2} (eq:sum-Rn) with
    Jacobian |d(alpha_1, alpha_2, beta_1, beta_2)/d(r)| = r_1 r_2 r_4, i.e. the published density IS the flat measure
    d^2alpha d^2beta of the article (eq:sum-fan, eq:fan-output-points).  vol R_2 = 1/24.
(2) Exact moments  m(p; q) = int_{R_2} prod_r alpha_r^{p_r} beta_r^{q_r} d^2alpha d^2beta  (all p, q with
    |p| + |q| <= 4), and the Taylor rule: a derivative d_{+a} on input letter r becomes alpha_r d_{+a} on E plus
    beta_r d_{+a} on E'.
(3) Cross-check of (2) against the published factorial-ratio coefficient c^{(2)} (eq-sum-N4-coeff) on a set of
    moment partitions.
Writes region.json
"""
import itertools, json, random
import sympy as sp

r1, r2, r3, r4 = sp.symbols("r1:5", positive=True)
alpha = [sp.expand((1 - r1) + r1 * (1 - r3) * (1 - r2)), sp.expand(r1 * (1 - r3) * r2), sp.expand(r1 * r3)]
beta = [sp.expand(r4 * (1 - r2)), sp.expand(r4 * r2), sp.expand(1 - r4)]
DENS = r1 * r2 * r4


def integrate_cell(poly):
    """int over 0<r1,r2<1, r3,r4>0, r3+r4<1 of poly * r1 r2 r4"""
    f = sp.expand(poly * DENS)
    f = sp.integrate(f, (r1, 0, 1))
    f = sp.integrate(f, (r2, 0, 1))
    f = sp.integrate(f, (r3, 0, 1 - r4))
    return sp.nsimplify(sp.integrate(f, (r4, 0, 1)))


def moment(p, q):
    return integrate_cell(sp.Mul(*[alpha[i] ** p[i] for i in range(3)]) * sp.Mul(*[beta[i] ** q[i] for i in range(3)]))


def published_c2(r0, s0, r11, r12, r22, s1, s2):
    """eq-sum-N4-coeff at n = 2 (r_{ik}, 1 <= i <= k <= 2)"""
    f = sp.factorial
    n = 2
    rin = r12 + r22                        # sum_i r_{i n}
    si = s1 + s2
    c = f(rin) * f(n - 1 + si) / f(n + 1 + rin + si)
    # prod_{j=1}^{n-1} 1/(n-j+1+sum_{k=j}^n sum_{i=1}^k r_ik)   (j = 1)
    c *= sp.Rational(1, 1) / (n - 1 + 1 + (r11 + r12 + r22))
    # prod_{j=1}^{n-1} (1+sum_{i<=j} r_ij)! (j-1+sum_{i<=j}[s_i+sum_{k>j} r_ik])! / (j+1+sum_{i<=j}[s_i+sum_{k>=j} r_ik])!
    j = 1
    c *= f(1 + r11) * f(j - 1 + (s1 + r12)) / f(j + 1 + (s1 + r11 + r12))
    return sp.nsimplify(c)


def main():
    out = {}
    J = sp.Matrix([alpha[1], alpha[2], beta[1], beta[2]]).jacobian([r1, r2, r3, r4])
    det = sp.factor(J.det())
    out["Jacobian d(alpha1,alpha2,beta1,beta2)/d(r)"] = str(det)
    out["Jacobian equals the published density r1 r2 r4 (up to sign)"] = sp.simplify(det - DENS) == 0 or sp.simplify(det + DENS) == 0
    out["alpha, beta sum to one"] = [sp.simplify(sum(alpha) - 1) == 0, sp.simplify(sum(beta) - 1) == 0]
    # chamber inequalities on random points, and injectivity/coverage via the volume
    random.seed(1)
    ok = True
    for _ in range(2000):
        a, b = random.random(), random.random()
        u, v = random.random(), random.random()
        if u + v > 1:
            u, v = 1 - u, 1 - v
        sub = {r1: a, r2: b, r3: u, r4: v}
        al = [float(x.subs(sub)) for x in alpha]
        be = [float(x.subs(sub)) for x in beta]
        ok &= al[0] / be[0] >= al[1] / be[1] - 1e-12 and al[1] / be[1] >= al[2] / be[2] - 1e-12
        ok &= min(al + be) > 0
    out["image inside the chamber alpha0/beta0 >= alpha1/beta1 >= alpha2/beta2 (2000 random points)"] = ok
    out["vol (cell with published density)"] = str(integrate_cell(sp.Integer(1)))
    out["vol R_2 = 1/((2!)^2 3!)"] = str(sp.Rational(1, 24))
    # mu_r > 0 (Kirchhoff positivity) identically: mu_1 = a0 b1 - a1 b0, mu_2 = a1 b2 - a2 b1
    mu1 = sp.factor(alpha[0] * beta[1] - alpha[1] * beta[0])
    mu2 = sp.factor(alpha[1] * beta[2] - alpha[2] * beta[1])
    out["mu_1 = alpha0 beta1 - alpha1 beta0 (factored)"] = str(mu1)
    out["mu_2 = alpha1 beta2 - alpha2 beta1 (factored)"] = str(mu2)
    # moments
    mom = {}
    for tot in range(0, 5):
        for p in itertools.product(range(tot + 1), repeat=3):
            for q in itertools.product(range(tot + 1), repeat=3):
                if sum(p) + sum(q) == tot:
                    mom[f"{p} {q}"] = str(moment(p, q))
    out["moments m(p; q) = int_R2 prod alpha^p beta^q, |p|+|q| <= 4"] = mom
    rev_ok = True
    for key, val in mom.items():
        ps, qs = key.split(") (")
        p = tuple(int(x) for x in ps.strip("()").split(","))
        q = tuple(int(x) for x in qs.strip("()").split(","))
        rev = f"{tuple(reversed(q))} {tuple(reversed(p))}"
        rev_ok &= sp.Rational(mom[rev]) == sp.Rational(val)
    out["reversal symmetry m(p; q) = m(rev q; rev p)"] = rev_ok
    # (3) published Taylor coefficients c^{(2)} (eq-sum-N4-coeff).  In x_1 the difference (z_2 - z_1) carries the
    #     total weight alpha_1 + alpha_2 (split by the published partition into r_11 and r_12 pieces), (z_3 - z_2)
    #     the weight alpha_2 (r_22); in x_3, (z_1 - z_2) carries beta_0 (s_1) and (z_2 - z_3) beta_0 + beta_1 (s_2).
    #     Summing the published coefficients over the split r_11 + r_12 = m_1 (multinomial weights) must give the
    #     R_2 moment  int (alpha_1+alpha_2)^{m_1} alpha_2^{m_2} beta_0^{s_1} (beta_0+beta_1)^{s_2}.
    f = sp.factorial
    A, B, S1, S2 = alpha[1] + alpha[2], alpha[2], beta[0], beta[0] + beta[1]
    bad, tested = [], 0
    for m1, m2, s1, s2 in itertools.product(range(5), repeat=4):
        if m1 + m2 + s1 + s2 > 4:
            continue
        mine = integrate_cell(A ** m1 * B ** m2 * S1 ** s1 * S2 ** s2)
        pub = sum(published_c2(0, 0, k, m1 - k, m2, s1, s2) * f(m1) / (f(k) * f(m1 - k)) for k in range(m1 + 1))
        tested += 1
        if sp.simplify(mine - pub) != 0:
            bad.append([m1, m2, s1, s2, str(mine), str(pub)])
    out["published c^(2) (summed over the r_11/r_12 split) vs R_2 moments, total order <= 4"] = dict(tested=tested, mismatches=bad)
    json.dump(out, open("region.json", "w"), indent=1)
    for k, v in out.items():
        if not k.startswith("moments"):
            print(k, ":", v)
    print("number of moments:", len(mom))


if __name__ == "__main__":
    main()
