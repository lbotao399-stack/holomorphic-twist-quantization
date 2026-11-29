# Stage 32: linear antifield restoration, auxiliary-source matching, and covariant connections

This stage closes the finite-antifield and auxiliary-source ambiguities
of the stated local chiral bilinear calculation, and evaluates original
covariant-derivative connection kernels. The full physical
\(Q_1,Q_2,Q_3\) of all anomaly-free renormalizable off-shell theories
has not been derived. The complete results below have the stated
coupling, source and normalization scope.

## 1. A compatible linear antifield normalization exists at every loop

For zero gauge coupling, off-shell supersymmetry remains linear in the
original fields for every renormalizable superpotential, including
linear and mass terms. The [linear-antifield proof](chiral_antifield_normalization.md)
uses the exact Legendre source identity and a lower-order-matched
local transition to a supersymmetry-preserving reference regulator.
It constructs a symmetry-restored BMHV normalization in which

\[
\begin{aligned}
\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\phi_i^\ddagger}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\bar\phi^{\ddagger i}}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\Psi_{i\alpha}^\ddagger}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta F_i^\ddagger}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\bar F^{\ddagger i}}
=0,\qquad n\geq1.
\end{aligned}
\]

This fixes the particular two-loop antiscalar-antifield term left open
in Stage 31. It retains the already calculated one-loop finite scalar
restoration, every hatted counterterm and the full continued open
amplitudes. The reference regulator supplies existence, not numerical
BMHV coefficients. It is not equated to the independent nonlocal
hatted sector. A different finite canonical normalization can change
the antifield vertex; the construction specifies the normalization
used here.

The proof establishes a zero antifield coefficient. It does not give
the uncalculated field-only two- and three-loop restoring actions and
does not set the composite operations \(Q_n\) to zero.

## 2. The auxiliary-source ambiguity is calculated explicitly

The [independent source/current audit](physical_current_source_audit.md)
derives the exact local field-change identity

\[
R\!\left[\bar\phi_i\frac{\delta_l\Sigma_d}{\delta\bar F_j}\right]
=\bar\phi_i\frac{\delta_l\Gamma}{\delta\bar F_j}.
\]

The change of variables has triangular Jacobian one. It does not
eliminate either auxiliary field. In the inherited strict source
prescription the remaining finite two-loop completion is
\(-\bar\phi_i\delta_lS_{\mathrm{ct,finite}}^{(2)}/\delta\bar F_j\).
Its explicit antiscalar spectator excludes both \(\phi^kF^\ell\)
and two-fermion outputs. The first-order completion is zero because
the calculated one-loop finite action has no auxiliary field.

Every one of the 288 original two-fermion graphs of
\(i\sqrt2\bar\phi_iF^j\) corresponds to a completed-source partner
graph by its original auxiliary contact:

\[
(i\sqrt2)\left(\frac{\bar y^{jab}}2\right)(-1)
=-\frac{i\sqrt2}{2}\bar y^{jab}.
\]

All momenta, fermion orderings, hatted tensors and open output indices
are preserved by this bijection. Both actual partners have zero
irreducible \(\phi F\) output. The certificate also checks all
32 relevant lower-counterterm pools and the finite source completion.

## 3. The resulting local chiral bilinear coefficient

The numerical sector here has zero gauge coupling and masses and
coupling degree \(y^3\bar y\). The eighteen-class ordinary source
sum, its complete actual partner and all lower-source terms were
calculated in [Stage 31](../stage31/chiral_local_ward_review.md).
For one multiplet their local density, now with the finite-antifield
term fixed in the constructed normalization, is

\[
\boxed{
\frac{i\sqrt2\bar y y^3}{(16\pi^2)^2}
\left[
\frac{137}{216}(\psi_+\psi_-+\phi F)
-\frac38\Psi^\alpha
\left(C_d\frac{1+\gamma_5}{2}\right)_{\alpha\beta}
\Psi^\beta
\right].}
\]

The original Majorana matrix and ordered source-row product remain
distinct. No terminal spinor state is inserted into either output.
The corresponding complete eleven-term flavour polynomial for
\(\phi^kF^\ell\) is displayed in the source/current audit.

In the single-current local Ward prescription constructed in
[Stage 23](../stage23/physical-ward-identity.md), the source/current
audit identifies that polynomial as a partial physical
\(Q_2(\bar\phi_i\psi_+^j)\) output. Its one-multiplet coefficient is

\[
\boxed{\frac{137i\sqrt2\bar y y^3}{216(16\pi^2)^2}\phi F.}
\]

This uses the explicitly stated local action-principle and admissible
mixed current/source contact hypotheses. The current normalization is
the constructed one; a separately specified current scheme would
require its own comparison. The numerical local current primitive is
not supplied by this theorem. The original source convention excludes
independent finite changes of the composite basis.

The combined local output has derivative degree zero, since
\(5/2+1/2=\dim(\phi F)=3\). The infrared-safe scalar/fermion
configuration \((0,p)\) therefore fixes this local coefficient.
This argument does not give the remaining exchanged or general
momentum kernels of the separate ordinary graphs.

## 4. Original covariant connections and every ordered derivative word

The [first connection bubble](covariant_derivative_connection.md)
evaluates both placements of one covariant derivative in an original
two-gaugino source. It includes all sixteen labelled contractions,
the complete original cubic-species census, the correct positive
vector propagator in the \(e^S\) convention, all unreduced colour
factors, both output spinor indices and the full hatted slash.
The common exact first-moment integral is

\[
\frac{p_N}{32\pi^2}e^{\gamma_E\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
{\Gamma(2-2\epsilon)}.
\]

Its pole is \(p_N/(32\pi^2\epsilon)\), and its finite coefficient is
\(p_N[2-\log(p^2/\mu^2)]/(32\pi^2)\). Its complete open source
amplitude is given separately for both derivative placements; the
scalar first moment alone does not contain the colour or Wick signs.

The [arbitrary ordered-word assembly](covariant_derivative_connection_words.md)
keeps the two distinct internal/external source-endpoint assignments.
The independent [all-length tensor moment](connection_bubble_moments.md)
supplies the full Gamma quotient, nonzero metric term and complete
strict pole and finite sums before the source's exact barred Clifford
identity is applied. The one-loop result includes the zero polynomial
massless tadpoles from two connection vertices at the same source.
It does not replace the original connection vertices by ordinary
derivatives of a previously renormalized answer.

These are complete **one-loop connection contributions** at order
\(g^2\) for the stated two-gaugino sources, zero total source momentum,
original gauge and massless theory. They are inputs to the missing
higher-loop connection families. The full three-loop connection
contribution is not obtained by multiplying these answers by the
ordinary self-energy tables.

## 5. An explicit finite bulk contribution to the localized current

[The bulk localization calculation](bulk_current_localization.md)
differentiates the complete known one-loop finite superpotential
restoration. The coefficient of the derivative of the local selected
supersymmetry parameter is exactly

\[
-\frac{i\sqrt2}{6(16\pi^2)}
\left[
\bar y^{imn}y_{jmn}(\partial^\mu\bar\phi_i)\psi_-^j
+\sum_{m,n}y_{imn}y_{jmn}(\partial^\mu\phi^i)\psi_-^j
\right].
\]

All mass/background potential words contribute zero to the derivative
of the parameter. Their bulk variations are retained. This is a
calculated finite bulk-counterterm contribution to the current,
not a separately conserved current or the full renormalized current
operator.

## 6. Verification and remaining scope

```bash
python stage32/run_all.py --check --jobs 2
```

All five verification lanes passed in fresh interpreters without
regenerating their certificates. All 326 mathematical expressions in
the seven new Markdown documents also compiled successfully. The
moment proof is symbolic at arbitrary length;
its thirteen finite-rank controls check both routing-exchange tensor
coefficients and all listed Laurent values. The antifield proof is a
local-transition theorem; its finite Clifford examples are reproduction
controls, not a universal algebra theorem inferred from a few matrix
sizes. The current/source certificate records each original auxiliary
graph and all counterterm pools. Independent internal analytic reviews
checked the normalization proof, auxiliary/source signs, current scope,
connection signs, and full tensor-moment calculation.

The Stage 31 twenty-lane numerical verification remains the evidence
for its unchanged numerical packets. No hosted continuous integration,
external peer review, or new assessment score is claimed here.

Still required for the complete requested charges are the other
one-loop source/output and interacting gauge Ward sectors; all
remaining two-loop gauge, mixed and relevant-coupling source, partner
and contact coefficients; the other three-loop ordinary and
connection-source topologies and their proper forests; and the
complete joint source/current normalization in the interacting gauge
theory. General finite nonlocal hatted form factors remain separate
from the local coefficients proved here. No missing coefficient has
been assigned zero.
