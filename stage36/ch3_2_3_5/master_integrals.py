#!/usr/bin/env python3
"""Ch3-3: the two BMHV master integrals quoted in the proof of thm:bmhv-vs-hk, evaluated two ways.
 (1) exact d-dimensional tensor reduction with Gamma functions (sympy, d = 4 - 2 eps, Euclidean):
     <l_M l_N> = l^2 g_MN/d,  <l_M l_N l_P l_Q> = (l^2)^2 (g g + g g + g g)/(d(d+2)),  ghat^m_m = d - 4,
     int d^dl/(2pi)^d (l^2)^a/(l^2+Delta)^b = Gamma(a+d/2) Gamma(b-a-d/2) / ((4pi)^{d/2} Gamma(d/2) Gamma(b)) Delta^{a+d/2-b};
 (2) the Stage 25 engine rule: a log-divergent integrand with r hat factors gives R(n)/(16 pi^2 eps), n = d - 4, and the
     finite local part of an evanescent integrand is -2 R_1/(16 pi^2)  (bmhv.Engine.uv + hat_value).
-> out/master_integrals.json"""
import json
import sympy as sp
from pathlib import Path
eps, Delta = sp.symbols("epsilon Delta", positive=True)
d = 4 - 2 * eps


def I(a, b):
    return sp.gamma(a + d / 2) * sp.gamma(b - a - d / 2) / ((4 * sp.pi) ** (d / 2) * sp.gamma(d / 2) * sp.gamma(b)) * Delta ** (a + d / 2 - b)


# int lhat^2 / (l^2+Delta)^3 = (d-4)/d * I(1, 3)
J1 = sp.series(sp.simplify((d - 4) / d * I(1, 3)), eps, 0, 1).removeO()
# int lhat^2 lbar_mu lbar_nu / (l^2+Delta)^4 = gbar_mu nu (d-4)/(d(d+2)) * I(2, 4)
J2 = sp.series(sp.simplify((d - 4) / (d * (d + 2)) * I(2, 4)), eps, 0, 1).removeO()
J1, J2 = sp.nsimplify(sp.limit(J1, eps, 0)), sp.nsimplify(sp.limit(J2, eps, 0))
# engine rule: R(n) = (hat average) with n = d - 4; log-divergent part 1/(16 pi^2 eps) per unit; finite = -2 R_1/(16 pi^2)
n = sp.Symbol("n")
R1 = sp.diff(n / (4 + n), n).subs(n, 0)                    # lhat^2 -> n/(4+n) l^2,  int l^2/(l^2)^3 -> 1
R2 = sp.diff(n / ((4 + n) * (6 + n)), n).subs(n, 0)        # lhat^2 lbar lbar -> gbar n/((4+n)(6+n)) (l^2)^2, int -> 1
E1 = -2 * R1 / (16 * sp.pi ** 2)
E2 = -2 * R2 / (16 * sp.pi ** 2)
out = {"int lhat^2/(l^2+D)^3 [Gamma functions]": str(J1), "int lhat^2/(l^2+D)^3 [engine rule]": str(sp.simplify(E1)),
       "int lhat^2 lbar_mu lbar_nu/(l^2+D)^4 / gbar_mu nu [Gamma functions]": str(J2),
       "int lhat^2 lbar_mu lbar_nu/(l^2+D)^4 / gbar_mu nu [engine rule]": str(sp.simplify(E2)),
       "article values": {"first": "-1/(16 pi^2)", "second": "-gbar/(384 pi^2)"}}
print(json.dumps(out, indent=1))
Path(__file__).resolve().parent.joinpath("out", "master_integrals.json").write_text(json.dumps(out, indent=1))
