# An exact cubic-coupling BMHV source calculation

## Scope and result

The new calculation addresses the **order-\(g^3\) part of E4** for the
four ordered original operators
\(\bar\lambda_{\dot a}^{A}\bar\lambda_{\dot b}^{B}\), with
\(\dot a,\dot b\in\{\dot+ ,\dot-\}\). It retains all four original
external Majorana components and both full four-dimensional gauge indices.
The field output with three external legs is
\(\Lambda_i^C V_\mu^D V_\nu^E\).

In the Stage 25 BMHV continuation, with zero finite source and
source-variation redefinitions, its one-loop order-\(g^3\) coefficient
vanishes for all source and external indices. The exact arrays, including
all zero entries and the contributions of all three positions of the
action-breaking insertion, are in `audit_dr_g3.json`.

This is a direct original-theory computation. No heat-kernel coefficient,
on-shell restriction, cohomological reduction, or fit is used. The result
does not determine other source pairs, antifield outputs, two-loop terms,
or the matter-source completion. The mixed undotted/dotted source evaluated
in the same run is a nonzero numerical-algebra control, not a full Ward
answer for that non-BPS source.

## 1. Original action, insertions, and line numerators

Use the Stage 25 matrices, defined from the manuscript two-component
action, with

\[
\{\gamma^M,\gamma^N\}=-2\delta^{MN},\qquad
\widehat\gamma^m=\gamma_5\otimes\Gamma^m,
\qquad n=-2\varepsilon.
\]

Here \(n\) is the evanescent dimension, and
\(\Lambda=(\lambda_+,\lambda_-,\bar\lambda_{\dot+},
\bar\lambda_{\dot-})\) is exactly the existing field order. The coupling
and colour tensors remain those of `stage25/model.py`. Its relevant
original interaction and action-principle breaking insertion are

\[
\frac g2 F_{ABC}(C\gamma^M)_{ij}
\Lambda_i^A V_M^B\Lambda_j^C,
\]

\[
\Delta_0=-\frac{ig}{2}F_{ABC}(C\gamma^M)_{ij}
\Lambda_i^A(\Xi^TC\gamma_M)_k\Lambda_k^B\Lambda_j^C.
\]

The fermion numerator on an oriented internal line is

\[
-i\left[
 \gamma^\mu C^{-1}k_\mu
 +\gamma_5C^{-1}\otimes\Gamma^m\widehat k_m
\right],
\]

and its denominator is \(k^2\). Every internal index, including the
evanescent Clifford word, is retained until its contraction. The fixed
four-dimensional spinors selecting the two source components are the
same as in Stage 25. The chosen BMHV continuation has
\(E_{\bar\lambda}=0\), hence
\(E_{\bar\lambda_{\dot a}\bar\lambda_{\dot b}}=0\) exactly.

The source is even, so inserting the odd \(\Delta_0\) first introduces
no additional odd-source sign. The engine still derives all fermionic
Wick signs from the ordered original fields.

## 2. Exhaustion of the one-particle-irreducible graphs

The only nonzero species-compatible one-loop rings at order \(g^3\)
have the two-field source, one cubic \(\Delta_0\), and two
gaugino–gluon vertices. Their cyclic orders, beginning at the source, are

\[
(\Delta_0,gg,gg),\qquad(gg,\Delta_0,gg),\qquad(gg,gg,\Delta_0).
\]

All four internal lines are fermionic. Each \(gg\) vertex exposes its
gauge field, while \(\Delta_0\) exposes its remaining Majorana field.
There are 96 labelled Wick attachments for each displayed order before
the exact ring-orientation factor \(1/2\). Both assignments of the
external gauge legs are included.

The independent `dr_g3_scope.py` enumerates the competing cubic and
quartic vertices and proves their incompatibility with this ring. A
three-gluon vertex would require gauge lines at both of its internal
ends, while all adjacent available ends belong to fermions. A four-gluon
vertex likewise cannot connect the source and the three-fermion
\(\Delta_0\). Ghost vertices cannot form a connected ring with these
fermion ends. Every rigid-ghost mixing insertion supplies one excess
antighost, whereas ordinary ghost vertices and ghost propagators preserve
the ghost/antighost balance; none can contribute with the stated external
fields.

The exhaustion is about one-particle-irreducible source insertions, as in
the Stage 25 action-principle definition. Arbitrary connected diagrams can
also have tree branches; they are not silently being identified with
these rings.

## 3. Exact numerator and full-dimensional integration

Every fermion line supplies one loop-momentum factor. The numerator has
total rank four, including barred and evanescent momenta, and the four
denominators give \((k^2)^4\). The coefficient under consideration has
zero external momentum degree. No external Taylor term is omitted in
this channel.

After the exact Clifford and tensor contractions, denote the polynomial
numerator already used by the engine by \(R(n)\). The complete angular
denominator is

\[
(4+n)(6+n),\qquad
\left.\frac1{(4+n)(6+n)}\right|_{n=0}=\frac1{24},
\qquad
\left.\frac{d}{dn}\frac1{(4+n)(6+n)}\right|_{n=0}=-\frac5{288}.
\]

The code retains this denominator until extracting the ultraviolet
residue. If \(R_0,R_1\) denote the constant and linear coefficients of
that numerator, its angular pole-factor expansion computes

\[
\text{pole}=\frac{R_0}{24},\qquad
\text{angular pole-factor finite contribution}
=-2\left(\frac{R_1}{24}-\frac{5R_0}{288}\right)
=\frac{5R_0}{144}-\frac{R_1}{12}.
\]

This displayed finite contribution is not the full massive-integral
finite term when \(R_0\ne0\); the radial factor must also be expanded.
Every \(R_0\) vanishes in this calculation. Terms in the full radial
integral proportional to \(R_0\), including the infrared-mass and
subtraction-scale logarithms, therefore vanish too. An independent
evaluation introduces a positive auxiliary infrared mass before the
ultraviolet extraction. The exact rank-four tensor integral has scalar
factor

\[
\frac{(4\pi)^\varepsilon}{16\pi^2}
\frac{\Gamma(\varepsilon)}{24}
(m^2)^{-\varepsilon}.
\]

Together with \(n=-2\varepsilon\) and \(R_0=0\), this gives
\(-R_1/(12\cdot16\pi^2)\), independently of \(m\). The runner
checks equality with the full-angular-denominator extraction on every
component. Thus it does not interpret a massless scaleless integral as
an ultraviolet pole without an infrared prescription.

There is also an independent integrand-level pole control. The
four-dimensional Fierz tensor from \(\Delta_0\) has zero complete
symmetrization after combining its colour antisymmetry and the
Grassmann ordering. `dr_g3_scope.py` checks the full 64-entry identity and
a nonzero missing-term control. Every remaining hat contribution has a
positive power of \(n\). The exact computation checks the pole again on
each resulting colour and external tensor component.

## 4. Arithmetic and retained output

`dr_g3_engine.py` rebuilds the physical source and interaction tensors
from the exact matrices in `conventions.py`. All tensor arithmetic is in
\(\mathbb Q(i)\); the hat-index loop counting is in \(\mathbb Q(i)[n]\).
The existing Wick enumeration, colour canonicalization and Clifford-word
contractions are reused. The sole floating literal in that enumeration,
the orientation factor `0.5`, is replaced by the rational \(1/2\)
through an asserted syntax transformation.

For each of the four dotted-source pairs, the runner retains six colour
tensors and all \(4\cdot4\cdot4=64\) original external components:
**1,536 pole components and 1,536 finite components**, as well as the
separate insertion-position numerators. It records exact zero values
rather than suppressing small floating values. Its mixed-source control
has a nonzero finite residue and is also contracted with explicit
\(\mathfrak{su}(2)\) structure constants to ensure that it survives
Lie-algebra identities.

No raw mixed-source result is called a complete supersymmetry answer:
the mixed source's additional evanescent closure insertion has not been
computed. It is used only to show that the exact engine and the
evanescent finite-part extraction can return a nonzero result.

## 5. Finite prescription and scoring boundary

In the displayed field-output channel, the finite bulk restoring action
of Stage 25 contains no antifield on which the purely field-valued
\(\bar\lambda\bar\lambda\) source can differentiate. Its antibracket
with this source is therefore zero. A new transformation of
\(\bar\lambda\) linear in the chosen undotted supersymmetry ghost is
excluded by its dimension and Lorentz representation. We choose the
finite source redefinitions \(\delta\mathcal O_{\mathrm{fin}}=
\delta P_{\mathrm{fin}}=0\), so the evaluated insertion is the complete
answer in this stated prescription. An arbitrary finite redefinition of
the prescribed source-variation operator would define a different raw
representative and is not claimed to leave it fixed.

The stronger nonzero field-strength–gaugino result is evaluated in
audit_dr_g3_f.py and displayed in audit_dr_g3_f.md; it includes both
the linear and nonlinear sources and every direct and double insertion.
Together the calculations supply finite-family \(g^3\) partial credit in E4.
The antifield-dependent source map, other source pairs, and two-loop
dimensional regularization remain open. In particular the separate
matter-current triangle does not establish the matter composite
supercharge matching in E2–E3 and is not used to claim that credit.

## Reproduction

```bash
python stage26/dr_g3_scope.py
python stage26/audit_dr_g3.py
```

Both scripts write their exact JSON certificates beside the source.
The first gives an independent topology, sign and integration audit; the
second evaluates the full tensors and their residues.
