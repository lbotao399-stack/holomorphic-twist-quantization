# Stage 34 / gauge_family: s_1 of a general N=1 theory across the covariant gauge family (gap 1, sigma part of gap 4)

Costello heat-kernel BV (regulator eps, scale L, P(eps,L), subtracted cut Kcheck_eps), one loop, the covariant family
`Q^GF_cov(sigma)` of the article (ch05 `prop:gauge`), sigma in [0,1], from Q_LF (sigma = 0) to Q_std (sigma = 1).
For every pair of letters `c, phibar, psihat_+, fhat` (the 10 unordered pairs) and the gaugino pairs
`lambdabar = -1/2 d_+ c` (pairs `D_{+1}c X`), with W = Wbar = 0 and with W, Wbar (adjoint benchmark, y, ybar formal),
computed as exact polynomials in sigma, on the output with two fields:
the operator counterterm `O^CT,sigma = A_O log(eps) - B_O/eps` (graphs give A_O log(L/eps) + B_O/eps), the bulk
counterterm `S^CT = -A_S log(eps) + B_S/eps` and the QME-restoring finite part `-F_1`, the counterterm
`(s_0 O)^CT = A_P log(eps) - B_P/eps`, and `s_1^sigma O` (cut graphs - {F_1, O}).

**Also in this folder:** the answer to audit item **Ch6-1** (open-index Konishi across the family; section "Answer
to audit Ch6-1"), and a hand check of the sign of the Konishi counterterm in the article's own convention
(Discrepancies, item 1). All results are stated in **C135**; every sigma-dependent quantity is even in g, so the C111
engine numbers carry over unchanged (Conventions).


## Results

### Checks per pair (all exact, sigma symbolic; W = Wbar = 0 and y, ybar formal)

| pair | couplings | (L),(D) three-CT locks, all sigma | (dL),(dD) sigma parts | (Z) closure | (C) class of delta s_1 = 0 | (C') class sigma-free | (U) transport local |
|---|---|---|---|---|---|---|---|
| tr(D_{++}phibar psihat_+) | W = Wbar = 0 (gauge) | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(phibar D_{++}psihat_+) | W = Wbar = 0 (gauge) | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c c) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c c) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c fhat) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c fhat) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c phibar) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c phibar) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c psihat_+) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(c psihat_+) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(fhat fhat) | y, ybar formal | yes, yes | yes, yes | NO | NO | yes | NO |
| tr(fhat fhat) | W = Wbar = 0 | yes, yes | yes, yes | NO | NO | yes | NO |
| tr(fhat phibar) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(fhat phibar) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(fhat psihat_+) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(fhat psihat_+) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(phibar phibar) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(phibar phibar) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(phibar psihat_+) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(phibar psihat_+) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(psihat_+ psihat_+) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(psihat_+ psihat_+) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c D_{+-}c) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c D_{+-}c) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c c) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c c) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c fhat) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c fhat) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c phibar) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c phibar) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c psihat_+) | y, ybar formal | yes, yes | yes, yes | yes | yes | yes | yes |
| tr(D_{++}c psihat_+) | W = Wbar = 0 | yes, yes | yes, yes | yes | yes | yes | yes |

tr(fhat fhat): (Z), (C), (U) test the closure M s_1 O = 0 without the term s_1(s_0 O). fhat fhat is the one pair where the sigma-part of s_1(s_0 O) on two fields is nonzero; with it the closure M delta s_1 O + delta s_1(s_0 O) = 0 holds exactly in every part (closure_nonclosed.py, out/closure_b_b.json). Its transport needs U_sigma on the three-letter s_0 O: open.

### sigma-dependent pieces per pair (engine normalization, gl(2) traced, units g^2/16pi^2)

| pair | delta A_O (log of O^CT) | delta A_P ((s_0 O)^CT) | delta {A_S, O} | delta s_1 (terms) |
|---|---|---|---|---|
| tr(c c) | 0 | 0 terms | 0 terms | 0 |
| tr(c fhat) | -4*g**2*(sigma - 1)*(sigma + 1) [O]; -4*sqrt(2)*g**2*(sigma - 1) [tr(phibar psihat) [Konishi]]; I*g**2*(sigma - 1)*(sigma + 1) [tr(V_+adot d_+^adot c)] | 5 terms | 0 terms | 18 |
| tr(c phibar) | 2 terms | 0 terms | 0 terms | 0 |
| tr(c psihat_+) | 4 terms | 0 terms | 0 terms | 0 |
| tr(fhat fhat) | 0 | 0 terms | 0 terms | 40 |
| tr(fhat phibar) | -4*g**2*(sigma - 1) [O]; I*g**2*(sigma - 1) [tr(V_+adot d_+^adot bar_phi)] | 6 terms | 0 terms | 12 |
| tr(fhat psihat_+) | 0 | 0 terms | 0 terms | 16 |
| tr(phibar phibar) | 1 terms | 0 terms | 0 terms | 0 |
| tr(phibar psihat_+) | 4 terms | 0 terms | 0 terms | 0 |
| tr(psihat_+ psihat_+) | 0 | 0 terms | 0 terms | 0 |
| tr(D_{++}c D_{+-}c) | 5 terms | 0 terms | 0 terms | 0 |
| tr(D_{++}c c) | 3 terms | 0 terms | 0 terms | 0 |
| tr(D_{++}c fhat) | -2*g**2*(sigma - 1)*(sigma + 1) [O]; -2*sqrt(2)*g**2*(sigma - 1) [tr(D1phibar psihat) [Konishi tower]]; I*g**2*(sigma - 1)*(sigma + 1)/3 [tr(V_+adot d_+^adot c) [D1 on 2nd]] | 5 terms | 0 terms | 21 |
| tr(D_{++}c phibar) | 4 terms | 0 terms | 0 terms | 0 |
| tr(D_{++}c psihat_+) | 4 terms | 0 terms | 0 terms | 0 |

### Transport U_sigma (symmetrized local primitive of delta s_1, fitted to named operators)

* b::g: [rat]: -I*g**2*(sigma - 1)/6 tr(V_+adot d_+^adot bar_phi); -I*g**2*(sigma - 1)/6 tr((d_+^adot V_+adot) bar_phi)
* b::g: [log3_2]: -I*g**2*(sigma - 1) tr(V_+adot d_+^adot bar_phi); -I*g**2*(sigma - 1) tr((d_+^adot V_+adot) bar_phi)
* b::b: [rat]: delta s_1 not M-closed
* b::b: [log3_2]: delta s_1 not M-closed
* b::be: [rat]: I*g**2*(sigma - 1)/6 tr((d_+^adot V_+adot) psihat)
* b::be: [log3_2]: -I*g**2*(sigma - 1) tr((d_+^adot V_+adot) psihat)
* c:1:b: [rat]:  (+20 unfitted terms, see JSON)
* c:1:b: [log3_2]: I*g**2*(sigma - 1)/2 tr(V_+adot d_+^adot c) [D1 on 1st]; -I*g**2*(sigma - 1)*(2*sigma + 5)/6 tr(V_+adot d_+^adot c) [D1 on 2nd]; -I*g**2*(sigma - 1) tr(V_+adot lbar^adot) [D1 on 1st]; -I*g**2*(sigma - 1) tr(V_+adot lbar^adot) [D1 on 2nd]; -I*g**2*(sigma - 1) tr((d_+^adot V_+adot) D1 c)
* c:1:b: [log4_3]: -I*g**2*(sigma - 1)/2 tr(V_+adot d_+^adot c) [D1 on 1st]; I*g**2*(sigma - 1)/2 tr(V_+adot d_+^adot c) [D1 on 2nd]; I*g**2*(sigma - 1) tr(V_+adot lbar^adot) [D1 on 1st]; I*g**2*(sigma - 1) tr(V_+adot lbar^adot) [D1 on 2nd]; I*g**2*(sigma - 1)/2 tr((d_+^adot V_+adot) D1 c)
* c::b: [rat]: -I*g**2*(sigma - 1)*(sigma + 1)/6 tr(V_+adot d_+^adot c); -I*g**2*(sigma - 1)*(sigma + 1)/3 tr((d_+^adot V_+adot) c)
* c::b: [log3_2]: -I*g**2*(sigma - 1)*(sigma + 1) tr(V_+adot d_+^adot c); -4*I*g**2*(sigma - 1) tr(V_+adot lbar^adot)
* c::b: [log4_3]: 4*I*g**2*(sigma - 1) tr(V_+adot lbar^adot)

## Answer to audit Ch6-1 (open-index Konishi across the covariant family, sigma in [0, 1])

Audit text (CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md, Part II.1; `sec4_diagrams.tex` §6.1, `eq:konishi-O-ct`):
compute at general sigma and open (I, J) the UV-divergent Kcheck_eps-cut Konishi triangles, verify
`eq:three-ct-div-lock` with all three counterterms, and give how the finite remainder shifts Theta_cov,sigma,I^J.
Operator: `O_Kon,I^J = phibar_I psihat_+^J` (article definition), `s_0 O_I^J` as printed in §6.1.

**Verdict: completed, with two corrections to the article and one correction to the premise of the audit item.**
All statements are in **C135** (the live `sec3_action_gauges.tex`); every sigma-dependent quantity below is of order
g^2 (even in g), so the C111 engine numbers carry over unchanged, and the one odd-g object used, `s_0` itself, is
written directly in C135 (`s_0 phibar_N = +i g c^C phibar_K (t_C)^K_N`, `s_0 psihat^L = -i g c^C (t_C)^L_K psihat^K
- i sqrt2 d^L Wbar`, as in §6.1).

### 1. Which graphs depend on sigma (proved; checked by the engine)

In the coordinates shifted by Psi_1 the lines that carry sigma are the three lines of `fig:gf-sigma-lines`
(`sigma_free.py`, exact): the mixed line <V_mu D>, the ghost line <c D^dd> (factor 1 - sigma), and the d_susy insertion
line c -> lambda_+. All three are vector lines. For `O_I^J` both letters are matter letters, so:
* bubbles (quartic, and the 2 -> 1 bubbles) have two matter lines: sigma-free;
* a triangle O-I1-I2 depends on sigma iff the middle line k2 is <V_mu D> or <c D^dd>;
* **a Kcheck_eps cut on k1 (or k3)** joins phibar_I to its antifield phibar^dd, so I1 is the BRST vertex
  phibar^dd c phibar; its ghost line carries sigma through <c D^dd>, and D^dd has no vertex with a matter field: the
  graph is zero before integration. A cut on k2 leaves k1, k3 as matter lines: sigma-free.
* Hence the **only sigma-dependent graphs of O_Kon,I^J are the uncut V-D exchange triangles** (D on the scalar line,
  V_mu on the fermion line), colour factor `kappa^{AB} (t_A)^N_I (t_B)^J_L`. There is **no sigma-dependent cut
  triangle, no sigma-dependent 1/eps, no sigma-dependent insertion graph, no sigma-dependent one-field output**.

Correction to the audit premise: the "UV poles of the sigma < 1 gluon-exchange Kcheck_eps-cut Konishi triangles" are
absent; the sigma-dependent cut triangles are zero at the integrand level. This agrees with the author's own census
(`article_current/checks/enumerate_konishi_open.py`: 0 gluon/quartic cut triangles across (sigma, t, t', t'')).

### 2. The operator counterterm (computed)

`O^CT,sigma_Kon,I,1^J - O^CT,1_Kon,I,1^J = +(1 - sigma) (g^2 kappa^{AB} (t_A)^N_I (t_B)^J_L / 16pi^2) log(eps mu^2) phibar_N psihat_+^L`,
no 1/eps part, no output with one field.

* Two corrections to `eq:konishi-O-ct`: (i) **overall sign + instead of -** (same as the traced Konishi, see
  Discrepancies item 1); (ii) the output is the **full letter psihat_+^L** (psi_+ and Fbar^dd components with the same
  coefficient), not psi_+^L alone.
* Check on gl(2) with R = 2 + 2bar + 1 (open doublet indices; `cr_sigma.py`, `ch61_open.py`, table below): for gl(N),
  `kappa^{AB} (t_A)^N_I (t_B)^J_L = delta^J_I delta^N_L` (Fierz), so the prediction is coefficient 0 on the identity
  structure (O_1^2 -> phibar_1 psihat^2) and 1 - sigma on the trace structure (O_1^1 -> phibar_2 psihat^2).
  The trace reproduces C_2(fund) = 2 against C_2(adj) = 4 of the adjoint benchmark (4(1 - sigma)): the group factor
  of the Konishi sigma-log is C_2(R), confirmed with a representation other than the adjoint.

| operator -> output (gl(2) doublet, article indices) | sigma-part of log coefficient | other sigma-parts of the graphs | delta (s_0 O)^CT |
|---|---|---|---|
| O_1^1 -> phibar_1 psihat^1 | 1 - sigma (multiple of the component: True; M delta A_O = 0) | none | 0 |
| O_1^1 -> phibar_2 psihat^2 | 1 - sigma (multiple of the component: True; M delta A_O = 0) | none | 0 |
| O_1^2 -> phibar_1 psihat^2 | 0 (multiple of the component: True; M delta A_O = 0) | none | 0 |
| O_1^2 -> ghost/gaugino outputs at E_11, E_21 | 0 | none | 0 |

Tensor fit: alpha (identity structure): 0; beta (trace structure): 1 - sigma; (00,00) = alpha + beta: True; prediction alpha = 0, beta = 1 - sigma: True

### 3. The three counterterms of eq:three-ct-div-lock

* **Output with two fields** (computed): the sigma-parts vanish one by one. `(Q_BV + d_susy)(delta O^CT) = 0` (the
  letters are closed; computed `M delta A_O = 0`), `{delta S^CT, O_I^J} = 0` (delta A_S has no conjugate of phibar,
  psi_+, Fbar^dd), `delta (s_0 O_I^J)^CT = 0` (computed: no sigma-dependent graph of s_0 O_I^J with two outputs, the
  ghost leg would need a vertex with D^dd and a matter field). The right side (cut-graph poles) has no sigma-part.
  So on two-field outputs the relation reads 0 = 0 for the sigma-parts, at log(eps) and at 1/eps.
* **Output c phibar psihat (three fields)**: here `s_0(delta O^CT)` is nonzero (as the audit says):
  `s_0(delta O^CT)|_{c phibar psihat} = (1 - sigma)(g^2 kappa^{AB}(t_A)^N_I(t_B)^J_L/16pi^2) log(eps mu^2) i g c^C (phibar_K (t_C)^K_N psihat^L - phibar_N (t_C)^L_K psihat^K)`.
  Because `kappa^{AB} t_A (x) t_B` commutes with `t_C (x) 1 + 1 (x) t_C`, this equals the exchange triangles of the
  ghost term of s_0 O_I^J with c as spectator (same kinematic factor), i.e. the part of `delta (s_0 O)^CT` built from
  the same V-D exchange (proved). The remaining sigma-dependent three-field pieces (graphs of s_0 O_I^J with the ghost
  line in the loop; the sigma-dependent cubic BRST-vertex counterterms phibar^dd c phibar, psihat^dd c psihat of
  S^CT; the Wbar sector) are graphs with three output fields, which the engines do not evaluate: **open (not
  computed)**; Lemma composite-ct-trio pairs them.

### 4. The finite remainder: Theta_cov,sigma,I^J (computed)

`s_1^sigma O_Kon,I^J = s_1^1 O_Kon,I^J` on the two-field output for every sigma in [0, 1]:
**Theta_cov,sigma,I^J = Theta_std,I^J, no shift along sigma**, on the ghost/gaugino outputs (c lambdabar, the outputs
of Theta_std; checked with gauge output colours) and on the matter outputs; the transport U_sigma(O_I^J) = 0. Reasons:
no cut graph carries sigma (item 1) and the finite bulk term delta S_1^sigma contains no conjugate of a letter. The
sigma-dependence of O_I^J sits entirely in the scale log of item 2 (operator mixing at scale mu), not in s_1.

Files: `cr_sigma.py` (open-colour runs, `--open`), `op_sigma.py`/`s0ct_sigma.py` (`open_op` option), `ch61_open.py`
(checks, `out/ch61_open.json`, `tab_open_konishi.tex`), `ch6_1.tex` (LaTeX fragment: subsection, figure
`fig:gf-open-konishi`, proposition `prop:gf-open-konishi`, table `tab:gf-open-konishi`).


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


## Method (how the covariant family is computed)

**Family.** Exactly the article's family (ch05 `eq:Psi-t-def`, `prop:gauge`; identical in the author's live
`sec3_action_gauges.tex`):
`Psi_sigma = -c'_A (d.V^A + i sigma D^A + (1/2)(1 - sigma^2) kappa^{AB} B'_B)`, sigma in [0,1],
`Q^GF_cov(0) = Q_LF`, `Q^GF_cov(1) = Q_std`; the standard gauge is the engines' G0 (checked: G_sigma at sigma=1 equals
stage24 G0 entry by entry) and it is the start of the t-path to the split gauge.

**Coordinates.** The engines work in coordinates shifted by Psi_1 (antifields `phi^dd -> phi^dd + d Psi_1/d phi`).
This is a sigma-independent canonical transformation, the letters `c, phibar, psihat_+, fhat` contain no shifted
antifield, so they are the same functions in both coordinate systems. In these coordinates (`sigma_free.py`, all exact):
* the untwisted free differential M_0 and all vertices of S_int(xi_0) are sigma-independent;
* `G_sigma := T^-1 (q^2 K_0(sigma)^-1) T` (T = antifield shift from Psi_sigma- to Psi_1-coordinates) obeys
  `[M_0, G_sigma] = q^2`, `G_sigma^2 = 0`, BV self-adjointness, `G_1 = G0`;
* `d_susy` (matrix `Delta = M - M_0`) is a two-point vertex of the interaction (article ch05 Feynman rules of the
  family), because `[Delta, G_sigma] = (sigma - 1) X != 0`; chains `G Delta G Delta G = 0`, so a line carries at most
  one insertion; matter lines never carry one (`G Delta G = 0` on the chiral block).
* The only sigma-dependent lines that touch a vertex or a letter are (Figure in `gauge_family.tex`):
  (a) `<V_mu D>_sigma = sigma <V_mu D>_1`; (b) a new line `<c D^dd> = i(1 - sigma) D_{eps,L}`;
  (c) the insertion line `c -> [d_susy vertex D^dd (d_- lbar)] -> lambda_+`, `G Delta G = -i(sigma-1) q^2` on (c, lambda_+^dd),
  with two proper times. All other entries of `G_sigma - G0` pair with `c'^dd` or `B'^dd`, which occur in no vertex
  and no letter.

**Graphs.** `graphs(sigma) = graphs(1) + delta(sigma)`; graphs(1) are the stage31 standard-gauge runs
(`stage31/oneloop/out/op_*.json, s0ct_*.json, step0_bubbles_matter.json`, or `out/base/` for the gaugino pairs, made
with the unchanged stage31 scripts); `delta` = all graphs with at least one `dG = G_sigma - G0` line (class D) plus all
graphs with d_susy insertions (class I, lines G_sigma, the cut on any sub-line). Same modes, colours (gl(2) double
line, traced operator, outputs E01 at p1 = b, E10 at p2 = c), weights and sign rules as stage31 (validated:
`sigma_engine.check_chain_vs_triangle`, `check_dsusy_vertex`; `op_sigma.py --fullcheck`: triangle(G_sigma) -
triangle(G0) = sum of the dG combinations, exact). sigma is a symbol (engine ring slot 15), so every result is an exact
polynomial in sigma.

**Cohomology with local primitives (`holo_exact.py`).** The stage31 test `Pi Pi O = 0` is sufficient but not necessary
for M-exactness: `Pi Pi O = iota*(t)` with t a D_H-closed functional on the holomorphic complex, and t may be
D_H-exact with a polynomial primitive. D_H = z_1 A_1 + z_2 A_2 is linear in the antiholomorphic momenta on two free
exterior modules; the Koszul homotopy `h = sum B^v_i d/dz_i(v)` gives `t = P_0 t + D_H(r(L) h t)`, with P_0 t the
cohomology class. Every use returns the exact identity `O = M F + iota*(class)` with F local.

**Evaluation.** On every relevant entry `G_sigma = G0 + (sigma - 1) E` with E sigma-free (lines (a), (b)), so each
graph is expanded in the lines that carry E: the chains are evaluated without the symbol sigma and multiplied by
`(sigma - 1)^k` (k = number of E-lines); the term with no E-line is the stage31 graph (class D) or cancels in the
sum over cut placements (class I; `--checkzero` verifies this on the Konishi pair). The bulk run used the direct
G_sigma chains; the operator and (s_0 O)^CT runs use the expansion (identical results on the Konishi pair; memoization
checked separately on tr(c phibar)). Open chains are memoized per colour configuration.


## Conventions and the C135 conversion

**Engines.** All numbers are produced with the stage31/oneloop engine conventions (C111 colour signs, gl(2)
double-line adjoint benchmark with `W = y tr(phi^3)/3`, `Wbar = ybar tr(phibar^3)/3`, weight exp(-S/hbar) through the
article d_P = -(engine propagator), s_1 and O^(1) = -chain, units 1/(16 pi^2)). Odd operators carry the source eta;
every result quoted as a multiple of the operator itself (`delta A_O = r(sigma) O`) is independent of the source and
trace normalization (`tr(XY) = -X_I Y^I`, stage31/konishisign), because both sides carry it.

**Sign of the operator-counterterm graphs.** The absolute sign of the graphs without cut (three propagators for a
triangle) is fixed by a chain of exact checks, none of which uses the operator logs themselves: the cut graphs have
the article's printed signs (stage31/konishisign, Ward identity); the bulk 1/eps lock `div(cut) + M B_S = 0` ties the
propagator sign of graphs without cut to the cut graphs (the control with the opposite sign fails, stage31 step0);
the three-counterterm locks `M A_O - {A_S, O} = A_P` (pairs with all three terms nonzero, e.g. tr(c fhat), tr(fhat fhat))
tie A_O to A_S. Hence `O^CT_1 = A_O log(eps)` with A_O the coefficient of log(L/eps) in the graphs.

**Group factors.** The gl(2) adjoint numbers are converted with the exchange tensor: every sigma-dependent graph
through O contains a gauge line between the lines of the two letters (lines (a)-(c) of Figure gf-sigma-lines are all
in the vector block), so its colour factor is `X_A := sum_A T_A^(X) T_A^(Y)`, the product of the generators acting on
the two letters (adjoint for c, fhat; R or R-bar for phibar, psihat). On a gauge-invariant pair `X_A = -C_2`, which
is `-4` for the gl(2) adjoint (SU(2): C_2(adj) = 2N = 4 in the kappa = -tr normalization, the normalization in which the
article's Konishi coefficient reads C_2(R)). So a gl(2) coefficient n of O becomes `-(n/4) X_A` in general, i.e.
`(n/4) C_2(R)` on the gauge-invariant matter pairs. Exceptions (a matter line between the letters) are listed where they
occur (colour-split runs `opsig_*_k2vector/_k2chiral`).

**C135 (author's rule of 2026-12-02).** The author's live text uses `nabla_mu = d_mu - i g V_mu`,
`delta V = -nabla c`, `delta phi = -i g c^A t_A phi`, `s c = +(g/2) C c c`. Relative to C111 (the engines) this is
`g -> -g` in every formula: terms even in g (all g^2 and y ybar terms below, and lambdabar = -1/2 d c) are unchanged,
terms odd in g (g y, g ybar) flip sign. Checked mechanically (`scan_g_parity.py`, `out/g_parity_scan.json`): all
1253 sigma-dependent coefficients in the 46 op, (s_0 O)^CT and bulk output files are of degree 2 in g (or g^0 y ybar inside
single graphs that cancel in the sums); no term is odd in g. So **every table below holds verbatim in C135**, including
the transport U_sigma and the open-index Konishi counterterm. Where s_0 itself appears in a formula (the three-field
output of Ch6-1), it is written directly in C135: `s_0 phibar_N = +i g c^C phibar_K (t_C)^K_N`,
`s_0 psihat^L = -i g c^C (t_C)^L_K psihat^K - i sqrt2 d^L Wbar`, `s c = +(g/2) C c c`.


## Discrepancies with the article

1. **Sign of the Konishi counterterm across the family (rewrite ch06 `lem:konishi-ct`(1) and its proof,
   `eq:konishi-O-ct`; same in the live `sec4_diagrams.tex`).** The article states
   `O^CT,sigma_Kon,1,div = -(1 - sigma)(g^2 C_2(R)/16pi^2) log(eps mu^2) O_Kon`.
   **Convention of our number.** Exactly the article's: weight exp(-S/hbar), vertices -S_int/hbar, lines P(eps, L)
   (the Gaussian of exp(-S)), and the bare operator `O^B_eps = O + hbar O^CT(eps)` of ch04 `eq:costello-source-eps`
   (additive, like `S^B = S_int + S^CT`), so `O^CT` is minus the eps-singular part of the graphs of `O_eps[L]`. If the
   graphs are `A log(L/eps)`, then `O^CT = +A log(eps mu^2)`. The engine source is `+tr(phibar psihat) =
   -phibar_I psihat^I` (stage31/konishisign section 6), but `delta A_O / O` is linear in the source, so that sign
   cancels. The engine's propagator-to-cut sign is fixed by the bulk 1/eps lock, whose control with the opposite sign
   fails; its cut graphs reproduce the article's validated `s_1 O_Kon` (konishisign).
   **Result in that convention.** The graphs are `+(1 - sigma)(g^2 C_2/16pi^2) log(L/eps) O_Kon`, hence
   **`O^CT,sigma_Kon,1,div = +(1 - sigma)(g^2 C_2(R)/16pi^2) log(eps mu^2) O_Kon`**. The discrepancy survives in the
   article's convention.
   **Where the article goes wrong: the first step of the proof.** The gluon-exchange integrand is
   `+g^2 kappa^{AB}(t_A)^N_I(t_B)^J_L delta_+^c q^2 D^3`, not `-...`. The V-D exchange is correspondingly
   `-g^2 sigma (...) q^2 D^3`, not `+...`; the relative sign of the two is right. The later steps are right:
   `int q^2 D^3 = +(1/16pi^2) log(L/eps)`, the rewriting as `log(eps mu^2) - log(L mu^2)`, and "the counterterm
   cancels the eps-dependence". Only the overall sign of the integrand flips, and the printed counterterm with it.
   The first step was checked by hand, independently of the engines (`konishi_sign_check.py`). It uses exp(-S),
   `<phi phibar> = 1/k^2`, `<psi psibar> = -sigma.k/k^2` (validated by the SUSY Ward identity in konishisign),
   `<V V> = kappa delta/k^2`, the vertices `+i g phibar V t d phi` and `-g psibar sigmabar V t psi` from `-S_int`, and
   `sigma^mu sigmabar_mu = -4`. It gives `+g^2 C_2 q^2 D^3 delta_+^b`. The sign flip enters at the Clifford
   contraction `k_mu k_rho sigma^rho sigmabar^mu -> (k^2/4) sigma^mu sigmabar_mu = -k^2`, combined with `i * i = -1`
   from the scalar vertex and the derivative.
   Agreement with the article: the factor (1 - sigma), the vanishing in Q_std, the multiplicativity (no mixing into
   tr(V_+ lbar) or anything else at two fields), the absence of a 1/eps part, and the sigma-independence of the
   Yukawa logarithm. Suggested fix: flip the sign of the two integrands in the proof of `lem:konishi-ct`, of the
   first line of `eq:konishi-O-ct`, and of `lem:konishi-ct`(1) (`-(1 - sigma)` -> `+(1 - sigma)`); also write
   `psihat_+^L` for `psi_+^L` on the output (Ch6-1).
2. **"The bulk counterterm at W = Wbar = 0 has vanishing bracket with the letters"** (same item): confirmed, and on
   every pair, fhat pairs included: `delta {A_S, O} = 0` on the two-field output for all sigma. The letter components
   are c, V_mu, lambda_-^dd (in fhat), phibar, psi_+, Fbar^dd (in psihat_+); their conjugates are c^dd, V^dd,
   lambda_-, phibar^dd, psi_+^dd, Fbar. The only term of `delta A_S` (table above) containing one of them is
   `V^dd_mu b_mu c`, a linearized gauge transformation, under which every letter is invariant at linear order; so the
   bracket vanishes term by term.


## Status of the claims

**Proved (exact identities between matrices, or general arguments):**
* In Psi_1-coordinates the family changes only three lines: `G_sigma = G_1 + (sigma - 1) E` on every entry that
  touches a vertex or a letter, with E = (V-D mixing of Q_std) + (unit c - D^dd line), plus the d_susy insertion line
  (G Delta G nonzero only on c -> lambda_+, proportional to sigma - 1); G Delta G Delta G = 0; matter lines carry no
  insertion. (sigma_free.py, all identities exact in (k, sigma).)
* Hence every one-loop sigma-dependent graph is a polynomial in sigma with a factor (sigma - 1), and the expansion in
  E-lines is exact (verified against the direct G_sigma computation, --fullcheck).
* At sigma = 1 the insertion graphs sum to zero (G0 Delta G0 = 0, [Delta, G0] = 0), so the interaction picture with
  d_susy as a two-point vertex reproduces the stage31 standard-gauge engine (checked numerically, --checkzero).
* The general form (Proposition ren-canonical(3)): s_1^sigma - s_1^sigma' = [s_0, U] + {delta S, -} (Costello family).

**Computed (exact, every pair of Table, sigma symbolic, W = Wbar = 0 and y, ybar formal, adjoint benchmark gl(2)):**
* the sigma-dependent parts of O^CT (log and 1/eps), of S^CT (A_S, B_S, F_1), of (s_0 O)^CT, of s_1 O;
* the three-counterterm relation at log(eps) and 1/eps for all sigma, and for the sigma-parts separately;
* delta s_1 is M-closed with zero class, = M U_sigma with U_sigma local (explicit), and {delta F_1, letters} = 0;
* the class of s_1^sigma is sigma-free and log-free (equal to the standard-gauge class, i.e. eq:all-16-general).

**Computed, Ch6-1 (open colour indices, complex representation):**
* open-index Konishi O_I^J on gl(2) with R = 2 + 2bar + 1 (doublet components, cr_sigma.py): the sigma-log has the
  exchange-tensor form kappa^{AB}(t_A)^N_I(t_B)^J_L (Fierz: identity structure 0, trace structure 1 - sigma), which on
  the trace gives C_2(fund) = 2, i.e. the C_2(R) of the adjoint benchmark with a representation other than the
  adjoint; no sigma-dependent cut graph, 1/eps, insertion graph or one-field output; delta (s_0 O)^CT = 0 on two
  fields; ghost/gaugino outputs sigma-free (Theta_cov,sigma = Theta_std).
* sign of the Konishi gluon-exchange integrand by hand, independently of the engines (konishi_sign_check.py).

**Open / not done:**
* the transport U_sigma on tr(fhat fhat): its sigma-part obeys M delta s_1 O + delta s_1(s_0 O) = 0 (verified),
  and the primitive needs U_sigma on the three-letter operator s_0 O.
* group factors beyond the Konishi family are assigned from the colour tensor of each graph class (exchange tensor;
  matter-loop product C_2(R) for the fhat mixing into Konishi), checked numerically on the gl(2) adjoint benchmark
  and, for the Konishi family, on the gl(2) doublet; no separate su(N) or su(3) fit.
* outputs with three or more fields: the cubic bulk counterterms (BRST and Yukawa vertices), the c phibar psihat
  output of the three-counterterm relation for open-index Konishi (Ch6-1 item 3), order g^3 covariant completions;
  the gauge-independence of physical correlators at order g^2 needs the cubic part of the field redefinition
  Xi_sigma (only the bilinear part is computed).
* sigma-family runs at derivative order >= 1: done for the gaugino pairs D_{+1}c X (all X) and for the Konishi
  tower tr(D_{+1}phibar psihat), tr(phibar D_{+1}psihat) (gauge theory); higher orders not run.
* for tr(D_{+1}c fhat) the rational part of U_sigma is given as a local primitive in components (exact identity),
  not decomposed into named operators.


## Status log (filled while the runs proceed)

* sigma_free.py: all checks pass (out/sigma_free.json).
* sigma_engine.py checks: d_susy vertex functional = matrix Delta on all 40 generators; chain == MK.triangle.
* op_sigma.py --fullcheck (g_be, gauge): triangle(G_sigma) - triangle(G0) = sum of dG combinations (log and finite).
* Chain memoization (2026-12-02): identical results on tr(c phibar) with and without the cache.
* bulk_sigma.py + bulk_post.py: delta O_1 M-closed, class 0, local primitive delta F; delta B_S = 0; M delta A_S = 0 and
  delta A_S = M(Xi) with Xi local (out/bulk_AS_primitive.json).
* holo_exact sanity: an M-exact input M(F) (F local) gives class 0 with the exact identity; the standard-gauge class
  `c(p1) c(p2) (k_{1,+.+}k_{2,+.-} - k_{1,+.-}k_{2,+.+})` is M-closed and is returned as a nonzero class.
* Pairs analysed with all checks passing (both W = 0 and y, ybar): tr(c c), tr(phibar phibar), tr(phibar psihat)
  (Konishi), tr(psihat psihat), tr(c phibar). On these, s_1 is sigma-independent (U = 0), (s_0 O)^CT and {A_S, O} are
  sigma-independent, and the only sigma-dependence is the multiplicative operator log r(sigma) O.
* tr(c fhat): delta A_O = 4(1 - sigma^2) O + 4 sqrt2 (1 - sigma) tr(phibar psihat) + i(sigma^2 - 1) tr(V_+ d_+ c);
  delta s_1 != 0, M-closed, class 0, U_sigma = tr(V_+ d c), tr((d.V_+) c), tr(V_+ lbar) with rational, log(3/2),
  log(4/3) coefficients (transport_fit).
* 2026-12-02 03:20: a local WIP commit made outside this agent (4d92bd4, "C123-C136 polish ... stage34 ...") included
  the files of this folder and rewrote the working tree (all mtimes 03:20). Contents were unchanged, but the running
  queue's log `out/run_main2.log` and the stdout/`time` files of the job running at that moment (op f^ phibar) were
  replaced, so the peak RSS of that job is not recorded. Nothing was committed by this agent.
* f^ phibar: all checks pass; delta A_O = 4(1 - sigma) O + i(sigma - 1) tr(V_+ d_+ phibar) (gl(2), engine units);
  U_sigma = (sigma - 1)[tr(V_+ d phibar), tr((d.V_+) phibar)] with rational and log(3/2) parts.
* f^ psihat_+: all checks pass; no sigma-dependent log (delta A_O = 0), delta A_P = 0, delta {A_S, O} = 0; delta s_1 != 0
  (rational and log(3/2)), class 0, U_sigma = (i/6)(sigma - 1) tr((d.V_+) psihat_+) [rational]
  - i(sigma - 1) tr((d.V_+) psihat_+) [log(3/2)], with psihat_+ = psi_+ + i sqrt2 Fbar^dd (engine components).
  op 1346 s / 816 MB, s0 359 s / 117 MB.
* Complex representation (cr_sigma.py): op_sigma with the field filter of ../complex_rep/cr_engine.py (gl(2) with
  R = 2 + 2bar + 1 inside gl(3)), queued after the derivative runs, for tr(phibar psihat_+) and tr(phibar phibar) on the
  fundamental component; prediction from the exchange tensor: one half of the adjoint coefficient.
* D_{+1}c fhat: all checks pass (op 5155 s / 1.37 GB peak, s0 359 s / 120 MB); delta A_O = (1 - sigma^2)/2 C_2 O
  + mixing into tr((D_{+1}phibar) psihat_+) and tr(V_+ d D_{+1}c); U_sigma log parts named, rational part as a local
  primitive in components.
* Konishi tower (gauge theory): tr(D_{+1}phibar psihat): r = (1 - sigma)/2; tr(phibar D_{+1}psihat): r = 1 - sigma plus
  (1 - sigma)/2 C_2 tr(D_{+1}phibar psihat); all checks pass; their sum D_{+1}O_Kon has r = 1 - sigma as O_Kon.
* Ch6-1 open-index runs (gl(2), R = 2 + 2bar + 1): 4 op + 4 s0 runs, 16-115 s each, <= 79 MB; alpha = 0,
  beta = 1 - sigma, everything else sigma-free. (A first attempt of this queue failed in 7 s per run because zsh
  does not split an unquoted variable into words; rerun with `run_open.sh`.)
* fhat fhat: s0 done (510 s, 210 MB; delta A_P = 0, the D and I classes cancel). The op run with full memoization
  reached 1.5 GB in its second colour configuration and was stopped (memory rule); rerun in the low-memory mode
  (chain memo cleared per graph family).
* fhat fhat (low-memory mode, 16 single-configuration processes, peak 962 MB, heavy configurations 860 s each,
  merged with merge_parts.py): delta A_O = 0, delta B_O = 0, delta A_P = 0, delta {A_S, O} = 0; the locks (L), (D),
  (dL), (dD) hold. delta s_1 O != 0 (rational and log(3/2), 20 terms each) and is not M-closed by itself: fhat fhat is
  the one pair where the sigma-part of s_1(s_0 O) on two fields is nonzero (cut bubbles of P = s_0 O with a d_susy
  insertion, 8 terms; s0ct_sigma.py --cut, 603 s, 238 MB), and closure_nonclosed.py verifies exactly
  `M delta s_1 O + delta s_1(s_0 O) = 0` in every part (the opposite sign fails). Its transport therefore needs U on
  the three-letter operator s_0 O, which is outside the two-field engines: open.


## Files and how to reproduce

| file | role | output |
|---|---|---|
| `sigma_free.py` | the family in the engines' Psi_1 coordinates: G_sigma, d_susy matrix, all identities | `out/sigma_free.json` |
| `sigma_engine.py` | engine extension: DATA keys `Gs, G0p, dG, E, M0, Dl`; d_susy two-point vertex functional; generic one-loop `chain` (memoized); validation | `out/engine_checks.json` |
| `op_sigma.py X dX Y dY matter` | sigma-dependent graphs through tr(X Y) (classes D: E-lines, I: d_susy insertions), unmarked + cut, triangles + quartic + 2->1 bubbles; `--fullcheck`, `--checkzero`, colour splits `--k2=vector|chiral`, `--q=...`; options for other colour embeddings and open-colour operators (used by cr_sigma.py); low-memory env switches `OPSIG_CCLEAR`, `OPSIG_NOCACHE`, `OPSIG_CLEARV` | `out/opsig_*.json` |
| `bulk_sigma.py matter` | sigma-dependent bulk bubbles (A_S, B_S, defect) | `out/bulksig_matter.json` |
| `bulk_post.py` | local primitive delta F_1 of the defect (holomorphic Koszul step) | `out/bulkpost_matter.json` |
| `s0ct_sigma.py X dX Y dY matter [--cut]` | sigma-dependent (s_0 O)^CT | `out/s0sig_*.json` |
| `base_runs.py` | standard-gauge base runs for the gaugino pairs with the unchanged stage31 scripts | `out/base/op_*.json, s0ct_*.json` |
| `holo_exact.py` | exactness with local primitives (engine homotopy K + Koszul homotopy of D_H) | - |
| `analysis_sigma.py` | assembly: locks (L),(D),(dL),(dD), closure (Z), class (C),(C'), transport (U) | `out/analysis_sigma.json` |
| `log_structure.py`, `decompose_logs.py` | sigma-log per pair: multiple of O, class form, mixing | `out/log_structure.json` |
| `opbasis.py`, `transport_fit.py "X:dX:Y:dY"` | named two-field operators; fit of U_sigma and of the log mixing | `out/transport_fit_*.json` |
| `cr_sigma.py X dX Y dY fund` | op_sigma with the complex-representation embedding of ../complex_rep (group-factor check) | `out/opsig_*_u2fund.json` |
| `logs_table.py`, `make_tables.py`, `summarize.py` | tables | `out/logs_table.json`, `tab_*.tex` |
| `assemble_readme.py` | concatenates the README parts | `README.md` |
| `ch61_open.py` | audit Ch6-1: open-index Konishi checks and tensor fit | `out/ch61_open.json`, `tab_open_konishi.tex` |
| `run_open.sh` | queue of the open-index runs (bash; one engine process at a time) | `out/run_open.log` |
| `konishi_sign_check.py` | hand check (no engine) of the sign of the Konishi gluon-exchange integrand | stdout |
| `run_bb.sh`, `merge_parts.py` | fhat fhat in the low-memory mode: one colour configuration per process, outputs summed | `out/bb_parts/`, `out/opsig_b_b_matter.json` |
| `closure_nonclosed.py b_b` | closure of the sigma-part with s_1(s_0 O) on the non-closed fhat fhat | `out/closure_b_b.json` |
| `scan_g_parity.py` | C135 check: no sigma-dependent coefficient odd in g | `out/g_parity_scan.json` |
| `ch6_1.tex` | LaTeX fragment for audit Ch6-1 (subsection, figure, proposition, table) | in `gauge_family.pdf` |
| `run_all.sh` | one engine process at a time, `/usr/bin/time -l` | `out/*.log, out/*.time` |
| `gauge_family.tex` (+ `body_*.tex`, `fig_sigma_lines.tex`, `tab_*.tex`, `preamble.tex`, `article_main.aux`) | LaTeX draft in the article's style, cross-references resolved against the article (xr-hyper) | `gauge_family.pdf` |

Order: `python3 sigma_free.py; python3 sigma_engine.py; ./run_all.sh bulk:matter op:... s0:... base_op:... base_s0:...;
python3 bulk_post.py; python3 analysis_sigma.py; python3 logs_table.py; python3 make_tables.py; latexmk -pdf gauge_family.tex`.

