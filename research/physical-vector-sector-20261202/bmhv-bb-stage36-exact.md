# Exact contracted BMHV \(s_1(bb)\) audit for the physical vector channels

The target is pure \(\mathcal N=1\) SYM, not the Lorentz-scalar \(F^2\)
source. On the BV complex the dictionary of the
[holomorphic-twist manuscript](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec3_action_gauges.tex)
is \(b_A=-\widehat f_A/4\), with
\(\widehat f_A=\kappa_{AB} f_{++}^B+2i\lambda^{\ddagger-}_A\).
Thus \(O_b=\kappa^{AB}b_A b_B=O_{\widehat f}/16\), where
\(O_{\widehat f}=\kappa^{AB}\widehat f_A\widehat f_B\).
For this audit, we sum the projected \(\xi^1\) diagrams in pure BMHV
with no exterior ghosts or antifields, but do **not** set the exterior
gaugino equation of motion or impose a transverse vector polarization.
Use \(d=4-2\epsilon\). The literal marked vertex uses the hat equation-of-motion defect of
\(\widehat f\). The exported field-sector engine uses \(f_{++}\) for its
unvaried site, since this projection has no exterior antifields. This
certificate does not extend that replacement to the raw BV channels.

## Upstream status and precise claim

The latest main-branch
[Stage 36 audit at 3dbdd6e](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/stage36/AUDIT_RESPONSE.md#ch3-2--open-index-f%CC%82_af%CC%82_b-boxes-the-oc-terms-of-%F0%9D%93%91_glue-and-the-g%C2%B3-weights)
already exported diagram records at \(g^2,g^3,g^4\) and fit the physical
color contractions numerically. In particular it corrected the
earlier \(g/6\) coefficient in the explicit local primitive to \(g/2\),
and left certain \(\xi^2\) antifield/antighost channels open.
Here the **recorded diagram coefficients are taken as inputs**:
this is an independent re-contraction and exact coefficient-level
check, not a re-derivation of the 712 momentum integrals. The certificate
covers all kinematic monomials, not a sampling of momenta or colors,
for \(SU(2)\) and \(SU(3)\); it does not certify other groups or the
uncomputed BV channels.

## Exact check

Let \(E^A=(\nabla_{+\dot a}\bar\lambda^{\dot a})^A\).
Use the following tensor structures in the Stage 36 order:
\[
\begin{aligned}
 T_1&=\kappa_{AB}(\nabla_{+\dot a}f_{++})^A\bar\lambda^{\dot a B},&
 T_2&=\kappa_{AB} f_{++}^A E^B,\\
 T_3&=\kappa_{AB}V_{+\dot a}^A(\nabla_+{}^{\dot a}E)^B,&
 T_4&=g C^E{}_{CD}V_{+\dot a}^C V_+{}^{\dot a D}E_E .
\end{aligned}
\]
The contracted normalized polynomial for the field projection,
through its three coupling degrees, is
\[
 \left.s_1(O_b)\right|_{\xi^1,\ \text{fields}}
 =\frac{g^2 C_A}{16(4\pi)^2}
 \left(4T_1+\frac43T_2-\frac23T_3+\frac12 T_4\right)
\]
in the checked Stage 36 representative, with \(C_A\) defined by the
adjoint Casimir. \(T_4\) starts one coupling order above the two-field
jet. Reconstruct these polynomials by expanding the derivatives and
commutators; do not determine their coefficients from a fit. The
coefficient \(1/2\) is also independently tested by the three insertion
classes at \(g^4\).

For the replay, use the engine dictionary
\(F_{abc}=\mathrm{tr}\,t_a[t_b,t_c]=i\sqrt2 f_{abc}\),
\(F_{acd}F_{bcd}=-2N\delta_{ab}\) and \(\mathfrak f=i\widehat f/2\)
for \(SU(N)\).
Strip the common \((i/\sqrt2)^n\) from the color of an order-\(g^n\)
record, and use \(U_{abc}=2 f_{abc}\).
Compute every contraction in \(\mathbb Z[\sqrt3]\) including explicit
delta identifications and closed index factors. Multiply each diagram
polynomial by a common denominator \(384\), retain its common Fourier
phase, and compare integer pairs \((a,b)\) for \(a+b\sqrt3\).
The target carries two fewer structure constants than its order
\(g^n\) records after factoring out \(g^2 C_A\); the relative
normalization is implemented explicitly in the replay, not obtained
from numerical least squares.

| Group | Coupling order | Exported records | Nonzero color–kinematic coefficients after contraction | Pole coefficients |
|---|---:|---:|---:|---:|
| \(SU(2)\) | \(g^2\) | 14 | 36 | 0 |
| \(SU(2)\) | \(g^3\) | 110 | 96 | 0 |
| \(SU(2)\) | \(g^4\) | 588 | 108 | 0 |
| \(SU(3)\) | \(g^2\) | 14 | 96 | 0 |
| \(SU(3)\) | \(g^3\) | 110 | 864 | 0 |
| \(SU(3)\) | \(g^4\) | 588 | 2,436 | 0 |

At \(g^4\) the separate linear–linear, mixed, and nonlinear–nonlinear
insertion sectors give \(7/6,\ -19/6,\ 5\) times the corresponding
piece of \(T_1\) in the stripped normalization. Their sum is \(3\),
where the class alone gives \(4\). Equivalently, the two opposite
signed sectors and the nonlinear–nonlinear sector must all be
retained; none can be substituted by the class contribution on its
own. The bare record denominators and each graph sign remain in the
input. With this color contraction their insertions combine
coefficient by coefficient, including the monomials that vanish
from the final polynomial.

## Why these are all field coupling orders, and what still needs work

In a one-loop connected pure-field graph with one source, the total
\(\sum_v(\mathrm{valence}(v)-2)\) is the number of exterior dynamical
legs. A cubic action or defect term carries \(g\), a quartic term
\(g^2\), and each extra vector in \(O_b\) or its literal marked
variation carries one additional \(g\). Two-valent insertions
contribute neither to that sum nor to the coupling count. Hence
these pure \(\bar\lambda+V^{n-1}\) sectors run at \(g^n\).
The field part of \(s_1(O_b)\) has dimension \(9/2\) at one rigid
ghost, with that ghost stripped, so such a local monomial has
\(4-n\) exterior derivatives. For \(n\ge5\) this is negative;
there is no additional local term from that sector. A vacuum or a
single-adjoint output is excluded here by fermion parity and simple
color invariance. This field-sector argument does not eliminate
ghost/antifield channels by extrapolation.

## A projected EOM term is not itself BV exact

Let \(\mathcal T_{\rm top}=[g^2]T_1\), where the coefficient extraction
acts inside the basis tensors, before the common \(g^2\) prefactor.
At highest field degree, invariance of \(\kappa\) gives
\([g^2]T_2=-\mathcal T_{\rm top}\); write the two covariant connections
in \(T_3\) and use the antisymmetric dotted contraction to obtain
\([g^2]T_3=-2\mathcal T_{\rm top}\), and the two dotted placements
in \(T_4\) give \([g^2]T_4=-2\mathcal T_{\rm top}\).
Thus the checked coefficient is
\[
 4-\frac43+\frac43-1=3 .
\]
These are relations among the projected field monomials, not in
off-shell BV cohomology. The candidate BV statement from Stage 36 is
about \(s_0\mathcal B_{\rm glue}\) **before** the projection, with the
lower coupling orders and antifield/ghost pieces present. Even if
\(\Pi_{g^4,\bar\lambda V^3}s_0\mathcal B_{\rm glue}\) is a nonzero multiple
of \(\mathcal T_{\rm top}\), this does **not** express
\(\mathcal T_{\rm top}\) as \(s_0\) of an operator. Both selecting a
coupling coefficient and dropping antifields can fail to commute with
\(s_0\). In particular the BV variation of \(\lambda^{\ddagger-}\)
has a nonzero field-only equation-of-motion term.

The formula is the checked off-shell **field projection** in the pinned
representative. On shell \(E=0\) in the unexpanded polynomial, leaving
the first term, but for the
full off-shell BV operator the missing quadratic-rigid-ghost
antifield channels and finite composite-source convention still
have to be checked separately. A tree \(s_0\)-exact candidate is
not sufficient to claim those graph sums are zero.

To replay, run
`node replay-bmhv-bb-stage36-exact.js ff_offshell.json ff4_offshell.json`
with the two [pinned Stage 36 datasets](https://github.com/lbotao399-stack/holomorphic-twist-quantization/tree/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/stage36/ch3_2_3_5/out).
The script checks their Git blob identities before parsing numbers.
