# Stage 40 — evanescent singular counterterms of the matter line (Paper I, Section 8)

Question: a one-loop singular counterterm such as `(1/eps) Psibar gammahat^m dhat_m Psi` (evanescent: zero at d = 4).
Does it arise in Paper I's single-Majorana BMHV scheme, and how is it treated?

## Result (Calculation `s09:calc:evpole`, Proposition `s09:prop:evanescent`)

One-loop pole of the matter two-point function, Feynman gauge, units `1/(16 pi^2 eps)` of `Gamma^(1)/Gamma^(0)`:

| graph | coefficient of `pbar-slash` | coefficient of `phat-slash` |
|---|---|---|
| (a) bar gluon | `g^2 T_A T^A` | `-2 g^2 (t_A dt^T d P_R + dt_A^T d t^A P_L)` |
| (b) hat gluon | `0` (finite `(4-d)/eps`) | `-(g^2/4)(t_A - dt_A^T d)(t^A - dt^AT d)` |
| (c) gaugino–scalar | `g^2 T_A T^A` | `0` |
| (d) Yukawa (W) | `(1/2) ybar y P_L + (1/2) d (ybar y)^T d P_R` | `0` |

`T_A = t_A P_L - d t_A^T d P_R`, `d = delta`. The `phat` and `pbar` coefficients differ, so the MS singular counterterm
contains an evanescent `Psibar gammahat dhat Psi` term:

- U(1), charges `+-q`, `W = 0`: `s_1|PsiPsi = (g^2 q^2/16 pi^2) (Psibar gamma^M d_M Psi - 2 Psibar gammahat^m dhat_m Psi)`;
- real basis of a real representation, `W = 0`: `(g^2/32 pi^2) Psibar (2 gamma^M d_M - gammahat^m dhat_m) t_A t^A Psi`;
- pure SYM gaugino ((a)+(b) only): d-covariant, as Paper I's `Z_2`.

(c) and (d) have zero `phat` coefficient for every representation (`P_L kslash P_R = kbar-slash P_R`), so every theory
with matter has an evanescent singular counterterm on the matter line; (a) adds one for complex representations.
This is the BMHV phenomenon of Bélusca-Maïto, Ilakovac, Mađor-Božinović, Stöckinger (arXiv:2004.14398).

Fates (Proposition `s09:prop:evanescent`): tree `Fin = 0`; one loop `Fin((hbar/eps) t_1) = 0` (Prop. 4.5);
order n: a vertex of the forests of `C_n` in `s_n O = Fin C_n` (Theorem `thm:cutforest`), where a hat index closed in a
loop gives `(d-4) x pole = finite local`; another choice of evanescent counterterms is a finite local `T`, and
`s'_n - s_n = sum_{a+m+b=n, m<n} T_a s_m (T^-1)_b`.

## Files

| file | content | memory |
|---|---|---|
| `matter_pole.py` | exact Clifford checks of the chains (a), (b) for nh = 1..4 hat dimensions; projector identity for (c), (d); the three instances | 37 MB |
| `matter_pole.json` | output | |

## Scope

- Checked here: the d-dimensional gamma algebra of (a), (b), (c), (d) and the instances.
- Taken from the four-dimensional literature (Machacek–Vaughn 1983, Feynman gauge): the `pbar` values of (c), (d),
  i.e. the Weyl-fermion anomalous dimension `gamma_psi = (1/2) Y_2(F) + xi g^2 C_2(F)` split into its graphs.
- Not computed: the gauge-field completion of the counterterm (three-point functions), and the finite two-loop terms
  that these evanescent counterterms produce.
