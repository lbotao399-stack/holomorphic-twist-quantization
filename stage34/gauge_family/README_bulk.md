## Bulk pieces (bulk_sigma.py, bulk_post.py; out/bulksig_matter.json, bulkpost_matter.json, bulk_AS_primitive.json)

Two external fields, all sectors (y, ybar formal), gl(2) colours, units g^2/16pi^2, engine fields; every entry below
is the coefficient of the bilinear monomial in `delta A_S` (S^CT_1 = -A_S log eps + B_S/eps), b = leg momentum.

| monomial (sigma-dependent part of A_S) | coefficient | colour |
|---|---|---|
| D D | 4 (sigma - 1)(sigma + 1) | C_2(adj) |
| V_mu D | 2 (sigma - 1) b_mu | C_2(adj) |
| V^dd_mu c | 2 i (sigma - 1)(sigma + 1) b_mu | C_2(adj) |
| cprime c | 2 sigma (sigma - 1) b^2 | C_2(adj) |
| c D^dd | -2 i (sigma - 1) b^2 | C_2(adj) |
| lambdabar D^dd | -2 i (sigma - 1) b_{-.} (two components) | C_2(adj) |
| lambdabar cprime | 2 (sigma - 1) b_{-.} | C_2(adj) |
| lambda_+^dd V_mu | 2 (sigma - 1) b_mu | C_2(adj) |
| lambda_+^dd D | -4 sigma (sigma - 1) | C_2(adj) |
| lambda_+^dd lambda_+^dd | 4 (sigma - 1)^2 | C_2(adj) |
| psibar^dd phibar | -4 sqrt2 (sigma - 1) b_{-.} | C_2(R) |
| phi^dd psi_- | 4 sqrt2 i (sigma - 1) | C_2(R) |

* No kinetic term of a physical field (phibar phi, psibar psi, V V, lambdabar lambda, Fbar F) depends on sigma: the
  mixed line <V_mu D> couples to the divergence of the matter current, which cancels the scalar propagator on both
  orientations of the self-energy. No bilinear carrying y or ybar depends on sigma (bulk outputs with three or more
  fields, e.g. the cubic Yukawa and BRST vertices, were not computed).
* `delta B_S = 0`, the cut bubbles have no sigma-dependent 1/eps, and `M delta A_S = 0` (exact).
* `delta A_S = M(Xi_sigma)` with Xi_sigma local (holo_exact): the sigma-dependence of the log counterterm is a field
  redefinition (BV canonical transformation), as Proposition ren-canonical(3) requires. Xi contains the rescalings
  `phibar^dd phibar` (-3(sigma-1)), `phi^dd phi` (2(sigma-1)), `psi_+^dd psi_+`, `Fbar^dd Fbar`, `c^dd c`, `V^dd V`, ...
  (choice of primitive, fixed up to closed bilinears).
* QME defect: `delta O_1^(2)` (rational, log(3/2), log(4/3) parts; from the d_susy insertion bubbles only) is M-closed,
  its Pi-projection is nonzero but D_H-exact with a polynomial primitive, so `delta O_1 = M(delta F_1)` with
  delta F_1 local (bulk_post.py). delta F_1 contains the fields D, D^dd, V, lambdabar, phibar, c, cprime, lambda_+,
  lambda_+^dd, phi and **none of c^dd, lambda_-, V^dd, phibar^dd, psi_+^dd, Fbar**, the conjugates of the letter
  components, so `{delta F_1, X} = 0` on every letter X: the derivation term of the transport vanishes on letters.
