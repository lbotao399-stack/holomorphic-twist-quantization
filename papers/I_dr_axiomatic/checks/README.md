# Sign checks: reader versus papers/I_dr LaTeX (2026-12-09)

The section writers of this edition found places where the author's Paper I reader and the LaTeX source
`papers/I_dr` disagree. They followed the reader. Each disagreement is settled below; in every case the reader
is right, and this edition carries the reader's version.

| item | reader | `papers/I_dr` | verdict | evidence |
|---|---|---|---|---|
| restoring counterterm (3.9) | a − b = −g²C₂/24π² | eq:bmhv-s-recover: a − b = +g²C₂/24π² | reader | (1) below; stage25 `test_restore.py`, X = 2/3, b − a = c₂/24π² |
| δS^part, S_V term | −ħ g²C₂/24π² S_V | ch03 l.153–160: + | reader | follows from (3.9) with b = 0 |
| ξ¹ subgraphs of ½{S,S} | +ħ g²C₂/24π² {S,S_V} | ch03: − | reader | ħ{S,δS₁} cancels them; follows from (3.9) |
| one-loop T, G pole residues (K₁, K₂) | T = (3/2, 1/2) | (3/2, 3/2) | reader | the poles cancel at d = 4: T = −G, G = (−3/2, −1/2); the reader's per-graph sums give (d−2)(d−4)/2(d−1) for every d |
| (3.6) prefactor | ħ² | ħ | reader | one-loop correction to a ħ propagator |
| λλD‡ term of Δ₀ | −igC^A_{BC}(ξ̄γ_Mλ^B)(ξ̄γ₅γ^Mλ^C)D‡_A | eq:bmhv-cme-defect: factors swapped (= minus) | reader | `bulk_defect_ddagger.py`: ½{S,S} computed in a Grassmann algebra with the paper's bracket and action equals the reader's term exactly |
| ξ² antifield defect | ((γ₅ξ)λ‡)(ξ̄γ₅∇̸λ **+** (ξ̄γ̄^μξ)∇_μD‡) | eq:bmhv-xi2-antifield-defect: − | reader | `antifield_defect.py`: δS/δλ·(γ₅ξ) on a periodic lattice, relative sign +1 |
| glueball counterterm per graph (Calc. 6.1) | (a) −3T₁₂; (b1) diag 5/6; (b2) 1/6; (b3) [[−1,−7/6],[−1/6,−1]]; three-gluon −9/4, 2(−9/8), 2·3/4, 3/8, −3/8 | — | confirmed graph by graph | `glueball_two_gluon.py`, `glueball_three_gluon.py` refit the stage36 engine poles (`stage36/ch3_2_3_5/out/ct_offshell.json`) per graph; totals −4 and −3. The reader's finer splits 21/32 + 3/32 and 1/8 + 1/4 are below the engine's graph labels |
| §9 δ-paired ψ̃f̃ network | D_SUSY −(r₁+r₂), D_BRST +(r₁+r₂) | — | consistent | `stage36/ch3_1_4/out/diagrams_H.txt` prints the opposite pair because its covariant (t_B t_D) network carries HK −1; each δ-paired network takes the normalization of its parent covariant network |

**(1) Restoring counterterm from dimensional reduction.** For pure SYM the BMHV action has no γ₅ in the
vector-like gaugino kinetic term, so its one-loop two-point functions are those of DREG. DRED preserves
supersymmetry at one loop, so the restoring counterterm is ΔΓ = Γ_DRED − Γ_DREG up to the invariant direction
S_V + S_λ:
- gluon: the 2ε ε-scalars screen, ΔΓ ⊃ +(1/3)(g²C₂/16π²) S_V (the known g_DR = g_MS(1 + g²C₂/96π²));
- gaugino (Feynman gauge): γ^Mγ^ργ_M = −(d−2)γ^ρ versus −2γ^ρ, ΔΓ ⊃ ε × (pole) = +(g²C₂/16π²) S_λ.

Hence a − b = (1/3 − 1) g²C₂/16π² = −g²C₂/24π².

Run from anywhere: `python3 checks/<script>.py` (the glueball scripts use the stage36 engine library).
