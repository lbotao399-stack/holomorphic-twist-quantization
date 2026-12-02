## The sigma-dependent logarithms (gap 4, sigma part)

`O^CT,sigma_1,div - O^CT,1_1,div = r_XY(sigma) (g^2/16pi^2) log(eps mu^2) (-T_XY) XY + mixing`, with the exchange
tensor `T_XY = kappa^{AB} T_A^(X) T_B^(Y)` (generators acting on the two letters in their representations); on a
gauge-invariant pair `-T_XY = C_2` (C_2(R) for matter letters, C_2(adj) for c, fhat). gl(2) coefficient n of O
gives r = n/4.

| pair | r_XY(sigma) | mixing (engine normalization) | from |
|---|---|---|---|
| tr(c c) | 0 | - | - |
| tr(c phibar) | 1 - sigma^2 | - | V-D line and <c D^dd> line (class D) |
| tr(c psihat_+) | 1 - sigma^2 | - | class D |
| tr(phibar phibar) | 2(1 - sigma) | - | V-D exchange, D on either scalar line |
| tr(phibar psihat_+) (Konishi) | 1 - sigma | - | V-D exchange (D on the scalar line) |
| tr(psihat_+ psihat_+) | 0 | - | D couples to no fermion |
| tr(c fhat) | 1 - sigma^2 | `+4 sqrt2 (1 - sigma) tr(phibar psihat_+)` (matter loop, insertion graphs; colour kappa^{AB} t_A t_B -> C_2(R)) and `i(sigma^2 - 1) tr(V_+adot d_+^adot c)` | classes D and I |
| tr(fhat phibar) | 1 - sigma | `i(sigma - 1) tr(V_+adot d_+^adot phibar)` (gauge-variant; M delta A_O = delta A_P) | class D |
| tr(fhat psihat_+) | 0 | - | - |
| tr(fhat fhat) | 0 | - (no sigma-dependent log; delta A_P = 0: the D and I classes cancel) | - |
| tr(D_{+1}c D_{+2}c) = 4 tr(lbar_1 lbar_2) | (1 - sigma^2) (class form; + an M-closed remainder R with r = (1 - sigma^2)/2 on O itself) | - | classes D and I |
| tr(D_{+1}c c) | (1 - sigma^2) (class form, as above) | - | classes D and I |
| tr(D_{+1}c phibar) | (1 - sigma)(sigma + 3)/2 (class form; r = (1 - sigma)(2 sigma + 3)/4 on O) | - | classes D and I |
| tr(D_{+1}c psihat_+) | (1 - sigma^2)/2 | - | class D |
| tr(D_{+1}c fhat) | (1 - sigma^2)/2 | `-2 sqrt2 (sigma - 1) tr((D_{+1} phibar) psihat_+)` (matter loop, C_2(R)) and `(i/3)(sigma^2 - 1) tr(V_+adot d_+^adot D_{+1} c)` | classes D and I |
| tr(D_{+1}phibar psihat_+) (gauge theory) | (1 - sigma)/2 | - | class D |
| tr(phibar D_{+1}psihat_+) (gauge theory) | 1 - sigma | `+(1 - sigma)/2 C_2 tr(D_{+1}phibar psihat_+)` (gl(2): -2(sigma - 1)); the total derivative D_{+1}O_Kon renormalizes with r = 1 - sigma, as O_Kon | class D |

For the gaugino pairs "class form" means: the class of delta A_O in the cohomology of M equals rho(sigma) times the
class of O, and rho/4 is quoted; delta A_O itself is r(sigma) O plus an M-closed bilinear R (log_structure.py).

* No pair has a sigma-dependent 1/eps or a sigma-dependent one-field (2 -> 1) logarithm.
* The superpotential enters no sigma-dependent logarithm: the y, ybar results equal the W = 0 ones on every pair
  (the Yukawa logarithm of Konishi, -4 y ybar O_Kon in stage31 units, is sigma-independent).
* Every sigma-dependent logarithm carries (1 - sigma); the c letter brings the factor (1 + sigma) through the
  <c D^dd> line, which is linear in (1 - sigma) and multiplies the V-D line sigma.
