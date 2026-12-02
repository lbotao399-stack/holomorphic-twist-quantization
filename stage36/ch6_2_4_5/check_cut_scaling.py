#!/usr/bin/env python3
"""Stage 36 / Ch6-2: independent numerical check that a cut one-loop triangle has NO log(eps) at any derivative order.

For numerators q^alpha of degree 2..4 (the degrees met with (m1, m2) = (1,0), (1,1) on (phibar, psihat), (c, fhat),
(phibar, fhat)), cut line c in {1,2,3} (exp(-eps k_c^2) - 1) and the two other lines int_eps^L, the exact Gaussian
q-integral (no Taylor expansion of exp(u beta^2 - gamma)) is integrated numerically over the two proper times on
[eps, L]^2 for eps = 2^-j eps_0, and compared with the all-order prediction of allorders.cut_parts:
    I(eps) = sum_{k>=1} C_k eps^-k + C_0 + o(1).
A log(eps) term c log(eps) would make R(eps) = I(eps) - sum_{k>=1} C_k eps^-k drift by c log 2 per halving; the drift
measured is reported.  Fixed seed, double precision (scipy dblquad, log-spaced proper times).  Units 1/(16 pi^2).
"""
from pathlib import Path
import json, math, random
import numpy as np
import sympy as sp
from scipy import integrate

from allorders import cut_parts, LOG

HERE = Path(__file__).resolve().parent
random.seed(36)
P1 = [random.randint(-6, 6) / 7 for _ in range(4)]
P2 = [random.randint(-6, 6) / 7 for _ in range(4)]
SHIFTS = [[0.0] * 4, P1, [a + b for a, b in zip(P1, P2)]]
L = 1.0


def moment(n, v, s2):
    """E[(z + v)^n], z ~ N(0, s2)"""
    tot = 0.0
    for j in range(0, n + 1, 2):
        tot += math.comb(n, j) * v ** (n - j) * s2 ** (j // 2) * (math.prod(range(j - 1, 0, -2)) if j else 1)
    return tot


def gauss(alpha, taus):
    """16 pi^2 * int d^4q/(2pi)^4 q^alpha exp(-sum tau_e (q - s_e)^2)"""
    T = sum(taus)
    u = 1.0 / T
    beta = [sum(t * s[mu] for t, s in zip(taus, SHIFTS)) for mu in range(4)]
    gamma = sum(t * sum(x * x for x in s) for t, s in zip(taus, SHIFTS))
    val = u * u * math.exp(u * sum(b * b for b in beta) - gamma)
    for mu in range(4):
        val *= moment(alpha[mu], u * beta[mu], u / 2)
    return val


def cut_integral(alpha, c, eps):
    a, b = [e for e in (1, 2, 3) if e != c]
    lo, hi = 0.0, math.log(L / eps)

    def f(s2, s1):
        ta, tb = eps * math.exp(s1), eps * math.exp(s2)
        t1 = [0.0, 0.0, 0.0]
        t0 = [0.0, 0.0, 0.0]
        t1[a - 1] = t0[a - 1] = ta
        t1[b - 1] = t0[b - 1] = tb
        t1[c - 1] = eps
        return (gauss(alpha, t1) - gauss(alpha, t0)) * ta * tb
    val, err = integrate.dblquad(f, lo, hi, lo, hi, epsabs=1e-11, epsrel=1e-11)
    return val, err


def main():
    shifts = [[sp.Integer(0)] * 4, [sp.nsimplify(x) for x in P1], [sp.nsimplify(x + y) for x, y in zip(P1, P2)]]
    alphas = [(1, 1, 0, 0), (0, 2, 1, 0), (1, 0, 1, 1), (2, 1, 1, 0), (0, 1, 2, 1), (2, 2, 0, 0), (2, 0, 1, 1)]
    out = {"p1": P1, "p2": P2, "L": L, "rows": []}
    l32 = math.log(1.5)
    for alpha in alphas:
        pred = cut_parts(alpha, shifts, sum(alpha) // 2)
        for c in (1, 2, 3):
            C = {k: complex(sp.N(v[c].subs(LOG[2], l32))).real for k, v in pred.items()}
            Rs = []
            for j in range(6):
                eps = 0.01 / 2 ** j
                I, err = cut_integral(alpha, c, eps)
                R = I - sum(C[k] * eps ** (-k) for k in C if k >= 1)
                Rs.append((eps, I, R, err))
            drift = [Rs[i + 1][2] - Rs[i][2] for i in range(len(Rs) - 1)]
            # least-squares fit R = C0 + c log(eps) + a eps log(eps) + b eps  (c must vanish)
            A = np.array([[1.0, math.log(r[0]), r[0] * math.log(r[0]), r[0]] for r in Rs])
            sol = np.linalg.lstsq(A, np.array([r[2] for r in Rs]), rcond=None)[0]
            row = {"alpha": alpha, "cut": c, "C_k": C, "eps": [r[0] for r in Rs], "I": [r[1] for r in Rs],
                   "R = I - poles": [r[2] for r in Rs], "C_0": C.get(0), "drift per halving": drift,
                   "quad err": max(r[3] for r in Rs),
                   "implied log(eps) coefficient (last halving)": drift[-1] / math.log(0.5),
                   "fit: C0, c_log(eps), a, b": [float(x) for x in sol], "fit C0 - exact C0": float(sol[0] - C.get(0, 0))}
            out["rows"].append(row)
            print(alpha, c, "C:", {k: round(v, 6) for k, v in C.items()}, "R:", [round(r[2], 6) for r in Rs],
                  "drift:", [f"{d:.1e}" for d in drift], "fit c_log:", f"{sol[1]:.1e}", "fit C0-C0:", f"{sol[0]-C.get(0,0):.1e}", flush=True)
    worst = max(abs(r["R = I - poles"][-1] - r["C_0"]) for r in out["rows"])
    worst_log = max(abs(r["implied log(eps) coefficient (last halving)"]) for r in out["rows"])
    out["max |R(eps_min) - C_0|"] = worst
    out["max |implied log(eps) coefficient|"] = worst_log
    out["max |fitted log(eps) coefficient|"] = max(abs(r["fit: C0, c_log(eps), a, b"][1]) for r in out["rows"])
    out["max |fitted C0 - exact C0|"] = max(abs(r["fit C0 - exact C0"]) for r in out["rows"])
    print("fit: max |c_log| =", out["max |fitted log(eps) coefficient|"], " max |C0_fit - C0| =", out["max |fitted C0 - exact C0|"])
    print("max |R - C_0| =", worst, " max implied log coefficient =", worst_log)
    (HERE / "out" / "check_cut_scaling.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
