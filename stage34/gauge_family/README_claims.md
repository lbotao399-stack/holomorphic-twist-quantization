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
