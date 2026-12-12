# Source-dependent one-loop BV identity in the positive action convention

This note gives a bare, off-shell 1PI version of the
[manuscript's BV Schwinger–Dyson identity](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex).
It also fixes the relative signs of the two same-cycle marked terms
and the two ordinary Ward brackets. The identity itself is
source-dependent; it does not determine the finite composite-source
counterterms or prove that two subtraction prescriptions coincide.

## Bare identity before projection

Use the action weight \(\exp(I/\hbar)\) and the convention
\[
 (A,B)=(-1)^{|A|}\{\Delta(AB)-(\Delta A)B-(-1)^{|A|}A\Delta B\},
\]
where \(\Delta\) is the flat BV divergence in canonical field and
antifield coordinates and \(|A|\) is parity. Only the dynamical
field coordinates are integrated. Their antifields and the rigid
ghosts are parameters. Keep an even arbitrary classical source
\(J(x)\) for the even operator density \(O(x)\):
\[
 I_J=I+O_J,\qquad O_J=\int J(x)O(x)\,d^d x.
\]
The BV bracket does not act on \(J\). It is distinct from the
linear Legendre source, denoted by \(\ell\), whose coupling is
\(L(\ell,\phi)\). In particular, nothing requires zero momentum
transfer at the composite insertion.

Set \(W=\hbar\log\int \mathcal D\phi\,
e^{(I_J+L)/\hbar}\) and
\(\Gamma_J=W-L(\ell,\varphi)\), with \(\varphi=\langle\phi\rangle\)
and \(L\) always ordered with the source on the same side.
Integration of \(\Delta e^{(I_J+L)/\hbar}\) is a total derivative
in a field coordinate and vanishes in the formal perturbative
integration-by-parts convention. Since \(L\) is antifield independent,
the only terms are the insertion
\(D_J+\hbar\Delta I_J\), where \(D_J=(I_J,I_J)/2\), and
\((I_J,L)\). The Legendre derivative
\(\delta_\varphi\Gamma_J=-\ell\) and the antifield derivative
\(\delta_{\phi^\ddagger}\Gamma_J=
\langle\delta_{\phi^\ddagger}I_J\rangle\) identify
\(-\langle(I_J,L)\rangle = (\Gamma_J,\Gamma_J)/2\).
Consequently
\[
 \tfrac12(\Gamma_J,\Gamma_J)=\langle D_J+\hbar\Delta I_J\rangle .
\]
For a perturbative field theory this step is used as the formal
identity of dimensionally regulated graphs with a common,
shift-invariant integration rule. It does not assume that the
regulated master bracket itself vanishes.

Let \(H=I^{(2)}\) be the Hessian in the dynamical fields, with gauge
fixing in place and about the variable mean field, and let
\[
 F_1(I)=-\tfrac12\operatorname{STr}\log(-H)
\]
denote the relative one-loop determinant. The convention for the
graded Hessian in this notation is the quadratic form in the
Gaussian, including the Majorana Pfaffian as the fermionic half
determinant. For an insertion \(A\), write \(F_1'(I)[A]\) for the
coefficient of a source of the required parity in \(F_1(I+\rho A)\),
with the parameter \(\rho\) on the left. The mean is held fixed:
indeed the derivative of the Legendre transform in the insertion
source gives the insertion expectation because the linear-source
derivatives cancel. This is why no uncanceled one-leg tadpole
occurs when expanding this expectation to one loop.
The order-\(\hbar\) identity is thus
\[
 (I_J,F_1(I_J))=\Delta I_J+F_1'(I_J)[D_J].
\]
Differentiate once in the even source along \(O_J\), then set the
source coefficient to zero. In the result below \(D=(I,I)/2\):
\[
 \begin{aligned}
 (I,F_1'(I)[O_J])+(O_J,F_1(I))
 &=\Delta O_J+F_1'(I)[(I,O_J)]+F_1''(I)[O_J,D]\\
 &=\Delta O_J-\tfrac12\operatorname{STr}
 \left[
 H^{-1}(I,O_J)^{(2)}
 -H^{-1}O_J^{(2)}H^{-1}D^{(2)}
 \right].
 \end{aligned}
\]
The odd insertion in the trace is interpreted with the
left-source prescription above. No replacement of \(D\) by a
four-dimensional tree value is made inside the trace.

## Meaning of the terms in the physical BMHV calculation

The first ordinary term varies the ordinary one-loop composite
amplitude, including both its linear and nonlinear Ward sewings.
The second brackets the tree composite with the ordinary bulk
one-loop 1PI action. These are the ordinary upper/lower source
and bulk families of the explicit calculations, not just
contractions of the curvature-only part of the source. On the
right, the first trace is the marked composite vertex; the
second trace inserts the **bulk** defect on the cycle through
the composite. It is not an additional independent finite
bulk restoring counterterm. Their relative inverse-Hessian sign
follows from differentiating \(H^{-1}\).

For the contracted \(bb\) source, \(\Delta O_J=0\) before
integration: its slots contain the vector field and minus
gaugino antifield but neither of the conjugate coordinates.
The flat divergence of the classical shifted action also
vanishes on the fixed chiral ghost ray. The only same-field
derivatives of the gauge variations are adjoint traces of
structure constants, which vanish. The rigid variations of
the vector, gaugino and auxiliary variable do not depend on
their own corresponding field, and the nonminimal shift in
the antighost variation does not depend on the antighost.
Equivalently the ordinary Lorenz gauge fermion shift has unit
BV Jacobian. These statements concern the flat contact terms,
not the evanescent breaking of the classical master bracket.

A useful locality consequence applies directly to the
**bare, one-rigid-ghost** part of this identity. Both the
marked \(bb\) vertex and the bulk supersymmetry defect have
already used the rigid ghost, so every other vertex on these
primitive marked cycles has degree zero in that ghost. In
particular there is no two-leg antighost–gaugino mixing on
those marked cycles. Every non-source interaction on such
a cycle has at least one nonconstant exterior slot. The
integrated one-rigid-ghost defect is the cubic gaugino
vertex, and so also has at least one exterior slot on the
cycle. At nonexceptional Euclidean exterior momenta,
distinct loop edges therefore have distinct inverse
momenta. Each massless soft point sees at worst one
quadratic propagator; the one-route scaleless tadpole is
zero in dimensional regularization. Thus no infrared pole
is needed for these terms. This reasoning would need a
separate repeated-route check at higher rigid degree.

After the physical exterior projection, the explicit
one-rigid-ghost completed-source variation and the integrated
bulk defect are evanescent. Use Schwinger Gaussian contraction
of hatted loop momenta before taking \(d\to4\): this pairs
their indices without dividing by \(d-4\). With no exterior
hatted momentum or tensor slots and the pinned physical hat
spinor projection, the surviving hatted scalar contractions
are polynomials in \(d-4\), and the zero-hat part vanishes
by the four-dimensional source identity or Fierz identity.
The surviving finite coefficient can therefore come only
from multiplying a simple ultraviolet pole. That pole is
the local Taylor polynomial in the external jets.
This gives a reason for locality of the complete **bare**
one-rigid-ghost 1PI Ward combination at nonexceptional
kinematics, independently of sampling momentum points.
It does not claim that every incomplete ordinary subset is
local, or that the exact finite *renormalized* \(s_1\) in
an unspecified source basis is this polynomial.

In a fixed renormalized calculation, add separately the
one-loop bulk and source counterterm brackets, including
evanescent counterterm pieces before projection. An
unregulated subtraction of two raw amplitudes, or dropping an
independent finite source change because the trace identity
holds, does not follow from the formula.

## Exact sign replay

The finite-dimensional replay implements one even field and
two odd fields with canonical antifields. It evaluates the
Gaussian by completing the even square and then performing
the two odd integrals. It computes the ordinary bracket,
each differentiated determinant term, and the BV Jacobian
separately, with the commuting coordinates still symbolic.
For one exact specialization, the ordinary source and bulk
coefficients are \(-2\) and \(-1\); the source mark, same-cycle
bulk mark and Jacobian are \(1,-6,2\). Both sums are \(-3\).
The other two tests also have nonzero same-cycle bulk and
Jacobian terms, and omitting either term fails.
This test checks the graded signs, not the physical continuum
momentum integrals, which are checked separately in the
[quartic field](bmhv-bb-g4-ordinary-field-all-colors.md) and
[quartic mixed](bmhv-bb-g4-ordinary-mixed-trace-probes.md) calculations.

```sh
python check-bmhv-bv-one-loop-source-hessian.py
```

[Exact sign receipt](out/bmhv-bv-one-loop-source-hessian.json).
