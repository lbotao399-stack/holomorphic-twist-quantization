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
