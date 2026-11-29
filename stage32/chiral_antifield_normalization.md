# Compatible original linear antifield normalization

For the **gaugeless off-shell matter theory**, the original linear
supersymmetry-antifield normalization can be maintained together with
bulk symmetry restoration at every loop order. This statement includes
arbitrary renormalizable linear, mass and cubic coefficients in the
superpotential and its independent Euclidean antichiral counterpart.

In this explicitly constructed normalization,

\[
\boxed{
\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\phi_i^\ddagger}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\bar\phi^{\ddagger i}}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\Psi_{i\alpha}^\ddagger}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta F_i^\ddagger}
=\frac{\delta S_{\mathrm{ct},d}^{(n)}}{\delta\bar F^{\ddagger i}}
=0,\qquad n\geq1.
}
\tag{1}
\]

In particular the finite two-loop coefficient of
\(\bar\phi^\ddagger\), the rigid supersymmetry ghost, and one
original Majorana field is exactly zero, with its spinor index open.
This resolves the specific normalization obstruction identified in
[the Stage 31 audit](../stage31/chiral_local_ward_normalization_audit.md).

Equation (1) is an existence and normalization result. It does not
say that every finite canonical prescription has the same antifield
vertices. It fixes elementary Ward transformations; it does not set
composite-source operations or the physical coefficients \(Q_n\)
to zero.

## 1. Original continued off-shell transformation

The fields, auxiliary fields, Majorana pairing and supersymmetry ghost
are the original ones. At zero gauge coupling the selected original
transformation is

\[
\begin{aligned}
Q_d\phi^i
 &=i\sqrt2\,\Xi^\alpha(C_d)_{\alpha\beta}\Psi^{i\beta},
&Q_d\bar\phi_i&=0,\\
(Q_d\Psi^i)^\alpha
 &=-i\sqrt2\,\Xi^\alpha F^i
   +i\sqrt2(\gamma^M)^\alpha{}_{\beta}\Xi^\beta
       \partial_M\bar\phi_i,
&Q_dF^i&=0,\\
Q_d\bar F_i
 &=i\sqrt2\,\Xi^\alpha(C_d\gamma^M)_{\alpha\beta}
       \partial_M\Psi^{i\beta}.
\end{aligned}
\tag{2}
\]

The gamma matrices and the derivative in (2) contain both barred and
hatted directions. All Majorana indices remain original and open.
The original fixed ghost has the barred entries specified in
[Stage 27](../stage27/matter_konishi.md); its hatted state is the
same original state used in the source calculations.

The transformation (2) is linear in the entire off-shell multiplet.
It does not depend on the superpotential. Keeping \(F,\bar F\)
is essential: substituting their field equations would destroy this
linear structure.

The interaction breaking in BMHV does not alter linearity of (2).
The proof below requires this linearity and the four-dimensional
off-shell supersymmetry algebra of the reference theory. It does not
require a new universal nilpotence identity for the continued algebra.

As a separate reproduction control, in each finite Clifford
realization used by the executable, the selected original ghost obeys

\[
\Xi^\alpha(C_d)_{\alpha\beta}\Xi^\beta=0,
\qquad
\Xi^\alpha(C_d\gamma^M)_{\alpha\beta}\Xi^\beta=0,
\qquad
\slashed p\slashed p=-p^2.
\tag{3}
\]

For those realizations the two possible coefficients in
\(Q_d^2\phi\) are the first two bilinears in (3), while the
two-derivative term in \(Q_d^2\bar F\) reduces to the first one.
The executable checks every field and spinor entry with one and
three independent hatted Clifford directions, two original constant
states each, and momenta with nonzero barred and hatted components.
These finite-dimensional controls are not a proof of universal
formal BMHV ghost identities, and no such inference is used below.

The full four-dimensional gaugeless off-shell supersymmetry
transformations, with both supersymmetry parameters and translations,
have the same linearity property. Their original linear continued
source couplings admit the same Legendre argument. No full continued
supersymmetry algebra is inferred from the displayed component.

## 2. Exact antifield identities before restoration

Include the original antifield couplings in the path integral and
ordinary sources for every original field. Differentiating with
respect to an antifield inserts the corresponding expression in
(2). Because that expression is linear, its expectation value is
the same linear expression in the mean fields. There is no connected
two-field fluctuation in this identity.

The Legendre transform is performed only in the ordinary field
sources. At fixed mean fields, its derivative with respect to an
antifield is therefore exactly

\[
\begin{aligned}
\frac{\delta\Gamma_d}{\delta\phi_i^\ddagger}
 &=i\sqrt2\,\Xi^\alpha(C_d)_{\alpha\beta}\Psi^{i\beta},
&\frac{\delta\Gamma_d}{\delta\bar\phi^{\ddagger i}}&=0,\\
\frac{\delta\Gamma_d}{\delta\Psi_{i\alpha}^\ddagger}
 &=-i\sqrt2\,\Xi^\alpha F^i
  +i\sqrt2(\gamma^M)^\alpha{}_{\beta}\Xi^\beta
     \partial_M\bar\phi_i,
&\frac{\delta\Gamma_d}{\delta F_i^\ddagger}&=0,\\
\frac{\delta\Gamma_d}{\delta\bar F^{\ddagger i}}
 &=i\sqrt2\,\Xi^\alpha(C_d\gamma^M)_{\alpha\beta}
     \partial_M\Psi^{i\beta}.
\end{aligned}
\tag{4}
\]

The antifield derivative conventions in (4) are the original
conventions in which the tree derivative equals the original
variation. Derivatives in (2) simply act on the mean fields in
(4). They do not generate an omitted contact correction.

Equivalently, the antifield term shifts the ordinary source by the
graded transpose of the linear transformation. In the Legendre
transform the shift of the ordinary source cancels its derivative
at fixed mean field, leaving precisely the original antifield
coupling. This derivation does not require invariance of the
regulated interaction action.

Thus (4) holds in the full continued BMHV algebra for any action
and counterterms that depend only on the fields. In particular it
holds before finite symmetry restoration, with every hatted pole
counterterm retained. It gives zero loop corrections to all its
right-hand sides.

This is stronger than a graph-counting observation, but by itself
does not prove compatibility with symmetry restoration. That is
the next step.

## 3. A field-only restoration exists

We use two general existence inputs, not numerical amplitudes from
another regulator:

1. Rigid renormalizable \(N=1\) supersymmetry admits a regulator
   based on higher derivatives with one-loop Pauli–Villars
   completion. West's construction preserves rigid supersymmetry
   [P. West, *Nuclear Physics B* **268** (1986), 113–124,
   DOI:10.1016/0550-3213(86)90203-8](https://doi.org/10.1016/0550-3213(86)90203-8).
2. After lower-order counterterms and normalizations have been
   matched, two admissible renormalizations of the same theory
   differ at the next order by a finite local functional with the
   original power-counting bound. The dimensional action principle
   and full local subtractions are established in
   [P. Breitenlohner and D. Maison, *Communications in Mathematical
   Physics* **52** (1977), 11–38,
   DOI:10.1007/BF01609069](https://doi.org/10.1007/BF01609069).

For clarity, locality here follows inductively from the ordinary
forest construction. Match all proper lower-order subtractions.
Subtract the external-momentum Taylor polynomial through the
superficial degree of a remaining graph. Its Taylor remainder is
ultraviolet convergent, and its regulator-independent renormalized
limit is the same in both constructions. Their possible difference
is therefore that local Taylor polynomial. Massless local
coefficients can be defined at nonexceptional momenta, or by the
usual infrared-safe local subtraction construction; an exceptional
infrared pole is not used as a counterterm.

No reference amplitude is substituted into a BMHV loop. The
reference is used only to establish that the symmetry-preserving
renormalization exists.

### Induction

At the tree level use the same original physical fields, auxiliary
fields, couplings and linear supersymmetry normalization in both
constructions. Antifields remain sources for linear variations.
The reference regulator therefore has the same exact linear
source identity as (4) for its physical Ward data.

Suppose the two renormalized physical effective actions have
already been matched through loop order \(n-1\), using the
calculated BMHV counterterms and field-only invariant finite
normalizations of the reference. This lower-order matching must be
done **before** comparing order \(n\); otherwise insertions of
lower-order local differences would produce nonlocal differences.

The next difference is a local functional. Both loop coefficients
have zero matter-antifield derivatives by (4). Hence their local
transition has zero matter-antifield derivatives as well. It is a
field-only functional.

Add this local transition as the finite BMHV counterterm of order
\(n\). At that order its direct contribution to the effective
action is its tree vertex. The resulting physical Ward identity
agrees with the invariant reference identity, so the necessary
bulk restoration is achieved without an antifield counterterm.

Any remaining invariant finite wave-function, superpotential or
vacuum normalization can be implemented by field-only invariant
functionals. Setting their independent homogeneous coefficients
to zero therefore does not force an antifield term. This
completes the induction and proves compatibility of (1) at every
loop order.

This is an explicit viable extension of the original linear
off-shell normalization. It is not an assertion that the
one-ended original graphs alone fixed the finite restoration.

### Compatibility with the calculated one-loop base

The first induction step is already supplied by the original
[quadratic](../stage30/chiral_quadratic.md),
[quartic](../stage30/chiral_quartic.md), and
[mass-dependent](../stage30/q3_massive_superpotential.md)
calculations. Their finite kinetic restoration is

\[
\begin{aligned}
\frac1{16\pi^2}\Bigg[
&\frac16\bar y^{imn}y_{jmn}
  \partial_\mu\bar\phi_i\partial^\mu\phi^j\\
&+\frac1{12}y_{imn}y_{jmn}
  \partial_\mu\phi^i\partial^\mu\phi^j
+\frac1{12}\bar y^{imn}\bar y^{jmn}
  \partial_\mu\bar\phi_i\partial^\mu\bar\phi_j
\Bigg].
\end{aligned}
\tag{5}
\]

The finite scalar potential is the negative of the separately
calculated original determinant polynomial. All these restoring
terms are field-only, and their combined one-loop Ward identity
uses the original linear transformations.

The individual restoring terms in (5) need not be invariant:
they cancel the regulator breaking. The additional homogeneous
finite terms used to match a reference normalization are invariant.
These two roles are distinct. The induction retains (5), its
prescribed continued extension, the potential restoration and all
hatted pole terms as the fixed lower-order BMHV inputs.

## 4. Scope of the reference comparison and hatted data

The local-transition comparison concerns renormalized physical
local Ward data. It is not an equality between a four-dimensional
reference amplitude and the full nonlocal hatted BMHV amplitude.
The reference does not supply an independent hatted momentum
sector. The original classical BMHV antifield coupling in (2)
is kept unchanged; it is not replaced by the reference coupling.
Only loop-order coefficients are compared, and those have zero
antifield derivatives in both constructions.
For example the Stage 31 terms containing
\(\hat p^2/p^2\),
\(\widehat{\slashed p}\bar{\slashed p}/p^2\), and
their logarithms remain independent continued kernels and remain
available inside further BMHV graphs.

The antifield identities (4), by contrast, are exact identities
of the original continued path integral. They retain the entire
\(\gamma^M\partial_M\) and every open Majorana index. The
local physical transition can be continued as a field-only BMHV
counterterm, without adding a finite evanescent antifield term.
All required evanescent pole tensors are still subtracted before
any subsequent loop integration.

Consequently the zero in (1) holds for the full original
antifield coefficient in this continued prescription. It does not
result from deleting hatted momentum, contracting an output with a
chosen state, or modifying the original propagator.

## 5. Canonical normalization remains a real freedom

The finite canonical mixing identified in the Stage 31 audit is
still possible in another normalization. The generator
\(\int\bar\phi^\ddagger\phi\) changes the transformation of
the antiscalar by a multiple of the original transformation of
\(\phi\), with the corresponding completion in the other fields
and action. It preserves the master equation as a canonical
change.

The executable checks this directly on the complete original
linear transformation: the commutator with this scalar mixing
changes the antiscalar row, while its anticommutator with the
original differential vanishes. Thus consistency of the algebra
does not exclude the mixing. Condition (4) excludes it as a
normalization choice, and Section 3 proves that this choice is
compatible with the required restoration.

For a nonlinear variation, the reasoning would fail already at
Section 2: the expectation value of a product is not the product
of its mean fields. The executable includes a quadratic-source
Gaussian negative control displaying the nonzero connected
fluctuation. In particular the present proof does not extend to
the nonlinear gauge-coupled transformations by omitting those
fluctuations.

## 6. The two-loop source consequence

Specialize to the massless degree \(y^3\bar y\) calculation.
Equation (1) gives the previously uncomputed antifield coefficient
exactly:

\[
\boxed{
\left.
\frac{\delta^2S_{\mathrm{ct},d}^{(2),\mathrm{fin}}}
 {\delta\bar\phi^{\ddagger i}\,\delta\Psi^{j\alpha}}
\right|_{y^3\bar y}=0.
}
\tag{6}
\]

The same zero holds for the corresponding derivative of
\(\Gamma_d^{(2)}\). No value of a different, field-only
two-loop restoring coefficient is assigned by (6).

Those field-only two-loop counterterms do not change the already
calculated two-loop ordinary bilinear source. A graph with a
bilinear source, one two-loop bulk counterterm and two outputs
has zero additional loops only for a quadratic counterterm. It
then has a single internal edge, which is a bridge. A quartic
counterterm would introduce one further loop, hence loop degree
three; a cubic counterterm has an odd number of internal slots.

The Stage 31 lower-source and actual-partner calculations
therefore combine with (6), in this compatible normalization, to
give the local completed-source Ward density

\[
\boxed{
\frac{i\sqrt2\bar y y^3}{(16\pi^2)^2}
\left[
\frac{137}{216}(\psi_+\psi_-+\phi F)
-\frac38\Psi^\alpha
\left(C_d\frac{1+\gamma_5}{2}\right)_{\alpha\beta}
\Psi^\beta
\right].
}
\tag{7}
\]

Both Majorana indices in (7) remain open in the coefficient
matrix. The full charge tensor and the source/rigid-ghost tensor
are not identified.

Equation (7) is a completed-source statement at the previously
stated coupling, local tensor and normalization. The separate
[auxiliary-source comparison](physical_current_source_audit.md)
now proves that the completed auxiliary equation-of-motion source
has zero coefficient in both displayed bilinear output sectors.
Under its stated local quantum-action-principle and admissible
current-contact conditions, that packet identifies the complete
local \(\phi F\) contribution to the physical charge on
\(\bar\phi\psi_+\). The explicit finite current primitive and
the full continued Majorana tensor remain distinct data. No full
\(Q_1,Q_2,Q_3\) result follows from (1) alone.

## 7. Reproduction

```sh
python stage32/chiral_antifield_normalization.py --check
```

The certificate records the proof inputs and scope, checks the
four full original transformation realizations and their canonical
negative controls, verifies the exact source-shift chain rule,
tests the source loop-order consequence, and reads the previously
verified local coefficients without recomputing their integrals.
The compatibility proof is the induction in Section 3; the
finite algebra checks are not a substitute for that proof.
