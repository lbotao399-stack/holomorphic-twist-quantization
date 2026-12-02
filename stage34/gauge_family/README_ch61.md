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

RESULTS_TABLE_CH61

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
