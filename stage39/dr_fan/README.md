# Stage 39 / dr_fan: the fan kernel at every loop order in dimensional regularization

Paper I (axiomatic edition), Section 10, subsection `s11:sec:drfan`
(`papers/I_dr_axiomatic/sections/s11_allloops.tex`): Axiom `s11:ax:fan`, Definition `s11:def:drline`,
Lemmas `s11:lem:hat` (hat Gaussian) and `s11:lem:ohm` (Ohm's law), Proposition `s11:prop:drfan` (red box
`s11:eq:drfan`), Calculation `s11:calc:fan2`, Corollaries `s11:cor:pu` and `s11:cor:scheme`.

## Statement checked

Fan Γ_n (Paper III, Proposition `prop:sn-fan`): letters at the root, vertices v_0..v_n, spokes t_r (root → v_r),
rails u_r (v_{r-1} → v_r), outputs E(p_1) at v_0 and E'(p_2) at v_n. Split-gauge Dolbeault lines with a
d-dimensional denominator, P_d(q) = Q^split(q̄)/q², have [Q_BV + d_susy, P_d] = 1 − q̂²/q². The Leibniz sum puts the
hat cut −q̂_c²/q_c² on one line c, sign (−1)^(c−1), lines in vertex order (t_0; t_1,u_1; …; t_n,u_n).

1. **Ohm's law (Lemma `s11:lem:ohm`).** At the Kirchhoff currents q_{t_r} = α_r p_1 + β_r p_2,
   q_{u_r} = −a_r p_1 + b_r p_2, the top coefficient of the cut numerator is
   (−1)^(c−1) [ … d²x_c^- … ]_top = t_c (t_0 ⋯ t_n)^(n−1) (p_1p_2)^n / U^n for **every** line c.
   That is t_c times one factor common to all lines. The contact term (t_c = 0) vanishes.
2. **Hat Gaussian (Lemma `s11:lem:hat`).** ∫ (−q̂_c²) e^{−Σ t_f q̂_f²} = ε U^ε ∂_{t_c} log U, and
   Σ_c t_c ∂_{t_c} log U = L (Euler).
3. **Flatness.** In the Kirchhoff coordinates (τ, α, β) of Paper III, the common factor times U^{−2} times the
   Jacobian τ^{2n}/∏ν_r³ is constant on R_n. The τ-integral n ε τ^{nε−1} gives Γ(1 + nε), and the limit d → 4 is
   the flat kernel on R_n, the heat-kernel value of Paper III.

## Scripts (exact rationals unless stated; each run ≤ 0.75 GB, measured with `/usr/bin/time -l`)

| script | checks | output (2026-12-11) | RSS |
|---|---|---|---|
| `closed_form.py` | item 1 in vertex order, with the Leibniz sign; chain saturation at c = t_0; t_r ν_r = τ = ∏t/U | n = 1..4: closed form for all cuts True; chain saturation True; t_r ν_r = ∏t/U True | 19 MB |
| `cramer.py` | Ohm + Cramer on other graphs: N_e/t_e common to all lines; Euler sum | fan n = 3 (seeds 1, 7), spider, cubic tree, bubble graph: common True; Euler sums 3, 3, 2, 2, 3, 3, 2, 2; cubic tree and bubble have value 0 (Laman) | 20 MB |
| `forms.py` | item 1 with lines ordered (s_0..s_n, c_1..c_n), Leibniz sign (−1)^i; ratio to (p_1p_2)^n ∏ν³/τ^{2n+1} | n = 1..4: common True; ratio +1, −1, −1, +1 = (−1)^{n(n−1)/2}, the sign of the reordering to vertex order | 18 MB |
| `flat.py` | item 3: G/∏ν constant on R_n, U ∏ν = 1 at τ = 1 | n = 1..4, three random points each: G common True; U∏ν = 1; G/∏ν = +1, −1, −1, +1 (same reordering sign as `forms.py`) | 19 MB |
| `wsym.py n` | DR weights t_c∂_c log U = 1 − R_eff(c)/t_c in (α, β), sympy | n = 1: (t_0, t_1, u_1) → (α_1, β_0, μ_1), the Feynman parameters of Corollary `s11:cor:pu` | 61 MB |
| `weights_n.py n N B seed` | Monte Carlo: per-line shares of the DR weight (1/n) t_c∂_c log U and of the heat-kernel chambers {t_c = min}, flat measure on R_n | see below | 736 MB (n = 2, N = 10⁶) |
| `weights_n2.py` | the same at n = 2 with fixed line names (earlier version of `weights_n.py`) | superseded by `weights_n.py 2 …` | < 1.5 GB |

## Monte Carlo shares (per line, as fractions of vol R_n; both columns sum to 1)

`weights_n.py 2 1000000 2 1` and `weights_n.py 3 500000 2 1`:

| line | n = 2 DR | n = 2 HK | n = 3 DR | n = 3 HK |
|---|---|---|---|---|
| t_0 | 0.24991(8) | 0.0814 | 0.19992(7) | 0.0139 |
| t_1 | 0.25002(8) | 0.1379 | 0.20005(7) | 0.0334 |
| t_2 | 0.25002(8) | 0.0811 | 0.19997(7) | 0.0338 |
| t_3 | | | 0.20004(7) | 0.0137 |
| u_1 | 0.12508(7) | 0.3498 | 0.06671(5) | 0.2599 |
| u_2 | 0.12497(7) | 0.3499 | 0.06664(5) | 0.3860 |
| u_3 | | | 0.06668(5) | 0.2592 |

The two regulators share the integrand among the lines differently and agree on the sum (Proposition
`s11:prop:drfan`). The DR column fits 1/(n+2) per spoke and 1/(n(n+2)) per rail (n = 1: 1/3 each). The observation is [proved in Stage 54](../../stage54/README.md) with every marked derivative moment.

## Scope (what this folder does and does not establish)

- **Established, every n:** dimensionally regularized split-gauge fans give the fan kernel, graph by graph.
  Proposition `s11:prop:drfan` is proved in the paper (Lemmas `s11:lem:hat`, `s11:lem:ohm`, Kirchhoff map,
  dominated convergence). The scripts check the algebraic identities exactly for n ≤ 4 and on non-fan graphs.
- **Paper I's Feynman-gauge BMHV scheme:**
  - n = 1: exact, from Theorems `thm:alld` and `thm:general-s1` (regrouping `s08:eq:merge`, Corollary `s11:cor:pu`);
  - n = 2: exact on tr(f̃f̃f̃), from Proposition `prop:s2-fff` (cell 1/24);
  - every n: holds under the collinear-twist grading of Paper III, Proposition `supp:prop-letter-grading`(2),
    whose status is recorded in Paper III, Remark `supp:rem-grading-status`.
- **Not evaluated here:**
  - Feynman-gauge BMHV graphs at n ≥ 3;
  - the d-dimensional acZ lines (1 − q̂²/q²) P_acZ;
  - the hat-odd remainder of the Feynman-gauge line cut (q̂² + q̸̂ q̸̄)/q²;
  - a local d-dimensional action that generates split-gauge lines with d-dimensional denominators for the vector
    multiplet.
