# Argument map of the rewrite (whole paper)

Principal results (outputs) and the inputs each one consumes. Edge types: **H** hypothesis used, **C** coefficient
supplied, **I** cited input, **A** application, **X** illustrative cross-check.

## Outputs
- **R1 One-loop supercharge in DR** — `thm:bmhv-general` (eq. `all-16-general`), Ch. 3 §3.5. Any renormalizable
  N=1 theory (g, R, W, W̄), BMHV with supersymmetry restored by finite counterterms; every derivative pattern; all
  orders in g on two-letter words (`prop:bmhv-covariant`).
- **R2 Quantum twist map** — `thm:path`, `thm:split`, `prop:push`, summary box with `\Ttwist`, Ch. 5.
- **R3 One loop, diagram by diagram** — `prop:konishi`, `prop:allentries`, `prop:gauge-dressing`, `thm:chiral-W`,
  `prop:s1-decomposition`, Ch. 6.
- **R4 All loops** — `thm:transfer` (existence), `thm:def` (matched coupling W̄(ħ)), `thm:obs` (pages equal),
  `thm:physical-shortcut` (operator-level supercharge), `thm:ct-independence`, `thm:rg-wbar`, Ch. 7.
- **R5 Universal bracket** — `thm:ren-bracket`, `prop:konishi-norm`, `cor:dr-ct-independence`, Ch. 8.
- **R6 N=4 one-loop superconformal structure** — `prop:n4-structure`, `prop:n4-ward`, Ch. 9.

## Story spine (what the reader must take away)
1. **Definition of s_n (Ch. 2 → Ch. 3 §3.2).** Ward identity → renormalized master equation of the action with a
   source for O (`eq:working-source`, `eq:working-source-qme`) → ŝ = s + ħs₁ + ħ²s₂ + … (`def:working-shat`).
2. **Freedom (Ch. 3 §3.2.2).** Finite counterterms of S = field redefinitions {S,F} + coupling redefinitions;
   finite counterterms of O = operator redefinitions 𝒵 = 1 + ħζ₁ + … (`eq:working-freedom`).
3. **Ambiguity (Ch. 3, `eq:working-ambiguity`).** ŝ′ = 𝒵⁻¹ŝ𝒵: s₁′ = s₁ + [s,ζ₁], s₂′ = s₂ + [s,ζ₂] + [s₁,ζ₁] −
   ζ₁[s,ζ₁], sₙ′ = sₙ + [s,ζₙ] + Rₙ(lower). Example `ex:raw-vs-pages`: s₂ moves, d₁ does not.
4. **Invariant (Ch. 3 §3.2.3).** Pages (BPS_r, d_r) of the ħ-filtration (`def:bps-pages`) — what Ch. 6–8 compare.
5. **All-orders-in-g form (Ch. 3 §3.4, Ch. 6 §6.5, App. B).** [∇_{+ȧ},∇_{+ḃ}] = −ig ε_{ȧḃ} f₊₊ (`eq:bmhv-nabla-commutator`,
   `eq:nabla-commutator`): antisymmetric parts are words with an extra letter, so symmetrized ∇-strings are the
   covariant completion of the twist's commuting ∂-strings; π_∞ maps one to the other (`prop:connection`).
6. **Counterterms through the twist (Ch. 7 §7.4–7.6).** Finite counterterms of S enter the pages solely through
   the matched coupling W̄(ħ) (`thm:ct-independence`); W̄(ħ) is RG-invariant up to flavour rotations, scale-dependent
   counterterms are field redefinitions (`thm:rg-wbar`); a choice sets W̄(ħ) = W̄.

## Dependencies
- Ch. 2 Ward identity / QME (`eq:primer-qme`, `eq:quantum-differential`) —H→ Ch. 3 §3.2 definition of s_n.
- Ch. 3 §3.1 BMHV counterterm space —A→ `eq:working-freedom` (six-parameter family = field + coupling redefinitions).
- Ch. 3 §3.2 pages —H→ Ch. 6 comparison, Ch. 7 `thm:obs`, Ch. 8 `prop:spg-covariance`.
- Ch. 4 Costello inputs (`inp:costello`, `prop:amwi_op`) —I→ Ch. 5 construction, Ch. 7 existence and transfer.
- Ch. 5 `thm:path` + `thm:split` + `prop:push` —H→ Ch. 6 diagram deformation (t, t′ bands) and Ch. 7 `thm:transfer`.
- Ch. 6 Konishi / 16-pair kernel —X→ R1 (same Q₁, independent regulator; `thm:bmhv-vs-hk`).
- Ch. 6 `prop:s1-decomposition` (QME kills cut-among-vertices graphs) —H→ Ch. 7 `prop:delta-s`.
- Ch. 7 `lem:first-order-variation` —C→ Ch. 3 `eq:working-action-ambiguity` (ζ_n identified).
- Ch. 8 `thm:ren-bracket` —A→ Konishi anomaly normalization (`prop:konishi-norm`), and —X→ R1/R3 agreement.
- Ch. 8 §8.4 Feynman integrals —C→ Ch. 3 simplex lemma, Ch. 6 log(3/2) cancellations, fan formula `prop:sn-fan`.
- App. B two loops + covariantization —X→ item 5 of the story spine.

## Open points recorded for the author (not resolved in the text)
- Ch. 6 `prop:gauge-dressing`(2b): the cube integral constant is −(3/2)log 2 (corrected); the F_std coefficient is
  now the named constant c_VV because the stated box values do not close both balances.
- Ch. 6 Konishi counterterm sign as stated in the old text does not cancel; the rewrite avoids the sign claim.
- Ch. 5 `thm:path` operator identity: kernel form verified; operator-form signs stated in words.
- Ch. 8 `prop:letter-grading-invariance`: Δ_can + J_L = 1 fails on λ̄, ∂c with J_L(Q₋) = −½ (see polishing report).
- Ch. 8 `cor:dr-ct-independence` step 3: gauge path Q_cov(σ) is quadratic in σ; relies on Costello's families of
  gauge fixings.
- Ch. 9: coupling rigidity is an explicit hypothesis; Q† = S is tested, not proved, in radial form.
