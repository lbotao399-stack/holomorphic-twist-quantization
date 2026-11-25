# Stage 23: calculating the original physical supercharge

This revision strengthens the physical interpretation of the holomorphic
kernels. It gives an operator-level calculation with explicit quantum
matching, checks the interacting component action directly in the author's
normalization, and distinguishes physical supercharge coefficients from
BPS-page differentials. The LaTeX source is updated; the compiled PDFs remain
the Stage 22 versions.

## Main statements

| Question | Result and location |
|---|---|
| How can holomorphic graphs calculate the original physical transformation? | [Constructive calculation theorem](physical-shortcut-theorem.md): ordinary bulk/source graphs define the comparison before the unknown composite Ward variation is inserted; a matched quantum cochain section gives an exact equality on completed original operators. |
| Which BV operation is the physical Noether supercharge? | [Physical Ward identity](physical-ward-identity.md): retain the rigid ghost, construct the localized current identity, and perform the quantum BRST reduction. The physical operator is the induced action of `D_1` on `H^0(D_0)`. |
| Can an externally fixed physical source prescription be recovered? | The calculation theorem expands the matching through three loops and retains the contractible-sector remainder. The target differential alone cannot determine that remainder. |
| Is the actual component action checked, rather than only an auxiliary engine? | [Direct action certificate](manuscript_cubic_certificate.tex): literal action coefficients, original sigma matrices, original free contraction and independent gauge/superpotential couplings. No coefficients are fitted to the CME. |
| Is there a direct loop calculation with those same action vertices? | [Konishi triangle](manuscript_konishi.md): exact physical and holomorphic projected contributions, full colour sum, Wick factors and an explicit exact-difference witness in the original normalization. |
| Does the one-loop comparison hold on the whole gauge path? | [Whole-path proof](standard-gauge-q1-path.md): exact polynomial interpolation proves all 16 letter-pair class identities on both affine segments, and supplies full raw `b,b` coefficients and homotopy primitives. This benchmark retains the historical Stage 12 engine conventions. |

The physical and BV statements are deliberately composed through the
quantum BRST deformation retraction. A coefficient of the full twisted BV
differential is not automatically the corresponding physical `Q_n` on an
unchanged operator representative.

## Direct physical component certificate

The two monograph transcription corrections are

$$
\begin{aligned}
(\nabla_\mu\phi)^I
&=\partial_\mu\phi^I-igV_\mu^A(t_A)^I{}_J\phi^J,\\
(\nabla_\mu\bar\phi)_I
&=\partial_\mu\bar\phi_I+igV_\mu^A\bar\phi_J(t_A)^J{}_I,\\
\mathcal L_{\mathrm{mat}}\big|_{\bar\lambda\bar\psi\phi}
&=+i\sqrt2g\bar\psi_{\dot aJ}(t_A)^J{}_I
\bar\lambda^{\dot aA}\phi^I.
\end{aligned}
$$

They are fixed independently by the original article's dual connection,
BRST covariance and canonical generator. The direct cubic CME residual
has **138**, then **24**, then **zero** field monomials when neither,
only the connection, and both corrections are made. The negative controls
retain the complete sparse nonzero residuals.

The final positive certificate uses exact `Q(i,sqrt(2))` arithmetic and
eight independent momentum components:

- All **40** quadratic-action variations match the independently reconstructed
  manuscript free differential.
- All **41** polynomial identities vanish: four cubic CME sectors,
  21 projection identities, four selected-routing bubbles, and 12 complete
  colour bubble channels.
- All **477** nonzero reference cubic monomials have at most one contact
  endpoint; the free matrices preserve the representation types.
- The complete bubble sum contains all **16** internal colour assignments.
  Its three sectors have nonzero reference colour factors `4,4,4`; all six
  standard-gauge controls are nonzero.
- A unique-tensor argument extends the finite cubic identities to arbitrary
  matter representations. At `W=0`, representation types also exclude every
  bubble containing an antichiral superpotential vertex.

These results remove the old engine-to-action convention comparison from
the stated finite component identities. They do not identify individual
old-engine graph weights with manuscript graph weights.

## A direct original-action Konishi coefficient

For the fixed completed Konishi source at `W = Wbar = 0`,
[manuscript_konishi.py](manuscript_konishi.py) contracts the original action
vertices with the original free propagators. It retains twelve independent
momentum components and all 16 internal colour assignments. The triangle
contribution to the total twisted BV differential is

$$
\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}
\bigl((\partial_{+\dot a}c)\bar\lambda^{\dot a}\bigr).
$$

Its free-cohomology coefficient on
$\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a})$
is exactly $i\sqrt2g^2/(16\pi^2)$. All **512** interval-sign checks and
**six** full-Wick versus triangle-factor checks pass. The power-divergent
and `log(3/2)` terms vanish. The physical and holomorphic projected
polynomials agree exactly.

The note distinguishes this total-BV contribution from the physical
Noether action after quantum BRST reduction. It also records the
additional data required for a complete fixed-prescription physical
answer; the displayed exact-difference primitive is not itself a closed
physical source counterterm.

## Exact one-loop transport data

On each affine gauge segment, every marked triangle has two ordinary
propagators and therefore degree at most two in the path parameter. The
three exact values determine its entire polynomial. All 16 projected
letter-pair answers are constant and equal the direct holomorphic answer.

For the raw `b,b` channel, all eight external momentum components and all
field/antifield outputs are retained. The standard-gauge local answer has
34 rational components and 30 logarithmic components. Its path dependence
is linear on each segment and has an explicit `Q_lin`-exact primitive;
the complete sparse data are in
[standard_gauge_q1_path.json](standard_gauge_q1_path.json).
All power-divergent coefficients in this channel vanish. The analytic
proper-time integration uses exact rational numbers and `log(3/2)`, with
no numerical quadrature.

## Corrections to the interpretation of loop order

The raw truncation statement applies in the specified holomorphic source
prescription. A finite physical source rescaling can introduce nonzero
raw coefficients at every loop order while preserving the current,
physical theory and letter count. The physical Ward note gives the exact
Konishi-source example.

The page differential on an order-`r` lift is represented by

$$
\sum_{j=1}^r s_j\mathcal O_{r-j},
\qquad
s\mathcal O_k=-\sum_{j=1}^k s_j\mathcal O_{k-j}\quad(k<r).
$$

The raw coefficient `s_r O_0` alone is insufficient. An exact finite complex
in [check_ward_algebra.py](check_ward_algebra.py) has no raw two-loop term
but a nonzero second-page differential. Its checks are recorded in
[ward_algebra.json](ward_algebra.json).

## Reproduction

Run from the repository root:

```bash
python stage23/manuscript_cubic.py --colour-bubbles
python stage23/manuscript_konishi.py
python stage23/check_ward_algebra.py
python -u stage23/standard_gauge_q1_path.py > stage23/standard_gauge_q1_path.log 2>&1
```

The two negative controls are expected to produce nonzero matter-CME
residuals. Their explicit flags make that expectation part of the check:

```bash
python stage23/manuscript_cubic.py --connection literal --antichiral-yukawa pre-fix --no-bubbles --expect-matter-cme-residual
python stage23/manuscript_cubic.py --connection covariant --antichiral-yukawa pre-fix --no-bubbles --expect-matter-cme-residual
```

## Remaining scope

The all-order statements retain the declared anomaly-free, formal
perturbative, relative-BRST, local-source and filtration hypotheses.
Coupling matching must be computed unless the stated rigidity condition
removes its deformation class. A fixed physical source prescription
requires its finite operator matching, and coincident products require
their specified contact terms. No finite cubic certificate proves an
unrestricted all-source cancellation theorem or supplies unevaluated
standard-gauge amplitudes at every loop order.

The resulting constructive statement is nevertheless stronger than an
isomorphism of BPS cohomology: it identifies the normalized physical
supercharge action on explicitly completed physical operators, before
taking supersymmetry cohomology, and gives the exact terms needed for a
specified original operator prescription.
