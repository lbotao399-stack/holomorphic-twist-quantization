#!/usr/bin/env python3
"""Independent hand check of the sign of the Konishi gluon-exchange triangle (lem:konishi-ct proof, first step).

Conventions (article_rewrite App. A and ch05, as validated in stage31/konishisign/README.md section 1):
  Euclidean weight exp(-S/hbar); vertices -S_int/hbar; lines hbar x (Gaussian of exp(-S)).
  sigma^mu = (-i, sigma_vec), sigmabar^mu = (-i, -sigma_vec);
  <phi^I(x) phibar_J(y)> = delta f(x-y), f(k) = 1/k^2;  <psi_b(x) psibar_adot(y)> = G(x-y), G(k) = -sigma.k / k^2;
  <V_mu^A V_nu^B> = kappa^{AB} delta_{mu nu} / k^2 (the sigma-independent part of P_sigma(V, V));
  S ⊃ (nabla phibar)(nabla phi) - i psibar sigmabar^mu nabla_mu psi, nabla = d + i g V t (C111; the graph is
  even in g, so C135 gives the same number).
Graph: O = phibar_I psi_+^I, its phibar line to the scalar-gluon vertex, its psi_+ line to the fermion-gluon vertex,
gluon between them, zero external momenta, loop momentum k on all three lines (routing derived in the README).
Result printed: the integrand coefficient c in  graph = c g^2 C_2(R) k^2 D(k)^3 delta_+^b phibar psi_b.
The article's proof states c = -1; with c = +1 the counterterm in the article's own convention O^B = O + hbar O^CT is
O^CT = +(1 - sigma) g^2 C_2/(16 pi^2) log(eps mu^2) O.
"""
import sympy as sp

I = sp.I
s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -I], [I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
one = sp.eye(2)
sig = [-I * one, s1, s2, s3]
sigbar = [-I * one, -s1, -s2, -s3]
k = sp.symbols("k0:4", real=True)
g = sp.Symbol("g")
k2 = sum(x ** 2 for x in k)

# clifford checks
assert sum((sig[m] * sigbar[m] for m in range(4)), sp.zeros(2)) == -4 * one
for m in range(4):
    for n in range(4):
        assert sig[m] * sigbar[n] + sig[n] * sigbar[m] == -2 * (1 if m == n else 0) * one

sigk = sum((sig[r] * k[r] for r in range(4)), sp.zeros(2))
G = -sigk / k2                                          # fermion line, momentum k
scalar = [I * g * I * k[m] / k2 for m in range(4)]      # vertex -S_1 = +i g phibar V_mu t d_mu phi, line d f -> i k_mu/k^2
gluon = 1 / k2                                          # kappa delta_{mu nu}/k^2
vert2 = [-g * sigbar[m] for m in range(4)]              # vertex -S_2 = -g psibar sigmabar^mu V_mu t psi
M = sp.zeros(2)
for m in range(4):
    M += scalar[m] * gluon * (G * vert2[m])            # (G)_{+ adot} (sigmabar^mu)^{adot b}
# angular average over S^3: k_mu k_nu -> delta_{mu nu} k^2 / 4
def avg(expr):
    expr = sp.expand(expr * k2 ** 3)                    # numerator polynomial (degree 2 in k)
    out = 0
    for m in range(4):
        out += sp.diff(expr, k[m], 2) / 2 * (k2 / 4)
    return sp.simplify(out / k2 ** 3)
Mavg = M.applyfunc(avg)
c = sp.simplify(Mavg[0, 0] / (g ** 2 * k2 / k2 ** 3))   # row b-index '+' = 0
print("integrand matrix (averaged) / (g^2 k^2 D^3):", sp.simplify(Mavg / (g ** 2 / k2 ** 2)))
print("c =", c)
assert c == 1 and Mavg[0, 1] == 0
print("OK: gluon exchange = + g^2 C_2 q^2 D^3 (article: -)")
