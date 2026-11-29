# Independent review of the mixed source and bulk matching

The review concerns the leading two-loop, degree-three field-output
coefficient of
\(f^A f^B\bar\lambda^E_{\dot a}\), with both source dotted indices,
all original Majorana outputs, and unreduced colours. It concerns the
matching of the complete prepared graph sum; it does not assign an
amplitude coefficient or extend the result to other sources.

## The ordinary degree-one pole must remain

The ordinary \(f\bar\lambda\) source has the full open pole

\[
 \frac{igF_{AEC}}{6(16\pi^2)\epsilon}
 \left[\slashed p\slashed H(p)\Lambda^C\right]_{\bar\lambda_{\dot a}}.
\]

Its first slash includes the subgraph-external hatted momentum. The
mixed-source proof retains it with the untouched **completed** other
field strength. Its one-loop species census also includes the ghost,
gauge-antifield, auxiliary-antifield and rigid-mixing possibilities.
The full-slash cancellation in the ghost/mixing families is an exact
inverse-propagator identity, and the remaining chiral constant row
vanishes. The completed source-antifield pair has one propagating leg
and cannot make a one-particle-irreducible loop. These justify the
stated completion of the pole; a purely barred ordinary-source basis
would not suffice.

## Continued variation and the pole operation

The proof uses a regular local open metric/Clifford basis. Varying a
hatted vector creates another open fermion path rather than an
internal dimension trace. The relevant fermion and antifield
variations are retained as complete open matrices. The apparent
rank-three term in the linear variation of the degree-one source pole
reduces by the identical-momentum Clifford identity to rank one. Its
same-commuting-state bilinear is zero. The nonlinear two-hatted-vector
term is retained and has no allowed remaining two-fermion
one-particle-irreducible graph at this coupling.

The actual two-loop antifield path census, including gauge-antifield
vertices and rigid mixing, bounds the external antifield path by rank
two after the full inverse-propagator cancellation. The possible
hatted three-vector branch contains the exact original
\(H(k)\cdot H(q)=0\) factor. The free physical antifield variation
does not append a hatted gamma; its hatted equation-of-motion part has
a physical external hatted derivative. This handles the overall
source pole without a general trace substitution.

The lower-coupling two-loop source pole with one field is also
accounted for. Its possible antifield coefficients have a hatted
derivative on the total external momentum or one free hatted vector
index. The latter can only have a rank-one constant-spinor bilinear
after its other indices are contracted. The original nonlinear
variation therefore produces no additional target two-fermion term.

## Finite source continuations

Section 4.1 of
[chiral_mixed_source_matching.md](chiral_mixed_source_matching.md)
distinguishes three logically different statements correctly:

1. Rank-one and rank-two bilinears between the same commuting hatted
   spinor vanish algebraically, by transpose.
2. A single unmatched higher antisymmetric word vanishes after the
   complete hatted metric contraction, since contracting two of its
   own indices gives zero. It is not declared a zero open numerator.
3. The possible rank-three/rank-three invariant has an identically
   zero graph coefficient **before** integration, by the complete
   adjacent-source-slash certificate.

The last statement survives a proper-source forest even when the
source vertex is inside the subgraph and its first propagator is
outside. In that case the source hatted slash is a matrix in the
subgraph-external momentum, independent of epsilon. It factors through
the inner Taylor and pole operations and remains adjacent to the same
momentum slash of the outside propagator. If the adjacent propagator is
inside, its source endpoint is inside too, and the full slash-squared
identity is available before the inner operation. No separate trace
of an unresolved inner word is used.

The remaining internal hatted-derivative continuation has the complete
zero original row displayed in the matching proof; its odd-hatted
part vanishes only under the complete Gaussian integral. The broader
finite source guard does not subtract the ordinary finite degree-one
bubble: that bubble has one open external hatted slash and no closed
internal hatted dimension trace. These are necessary distinctions in
this mixed channel.

## Bulk restoring terms and the mixed source contact

The separate
[bulk counterterm proof](two_loop_mixed_bulk_counterterms.md)
keeps the general split-rotation quadratic kernels and the original
Majorana vertex tensors. The ordinary internal finite insertions and
the breaking-counterterm cographs vanish by their full source rows,
including the hatted branches. The direct varied-field-strength
bracket has a second topology which is **nonzero** before its source
contact is included.

For this topology the ordinary pair has

\[
 \frac{1}{6\epsilon}
 +\frac5{18}-\frac16\log\frac{v^2}{\mu^2}
\]

through its finite coefficient. Its multiplier is the full regular
coefficient \(b_{\rm fin}(\epsilon)-r_{V,{\rm fin}}(\epsilon)\).
The contact with the completed ordinary source pole subtracts the
same \(1/(6\epsilon)\), with the same full multiplier and original
spinor/colour tensor. Thus positive-epsilon coefficients multiplying
the pole cancel before the limit. Only
\(b_{\rm fin}(0)-r_{V,{\rm fin}}(0)=0\) is needed. This does not
discard singular bulk coefficients multiplying finite ordinary
amplitudes; those remain in the pole/source Ward identity.

The nonzero coloured partner remains in the quantum action principle
and cancels as the identical renormalized partner insertion. No colour
trace or component deletion is used to remove it. The physical finite
lower-insertion graphs are retained as \(-R^{(1)}s_1\mathcal O\).

## Conclusion of this review

The mixed source and bulk proofs identify the complete prepared leading
graph coefficient with the stated field-output component of \(s_2\)
in the declared finite bulk/source/partner normalization. The proof
does not add a new finite source coefficient. It also preserves the
separate all-momentum original-spinor zero theorem: all twelve allowed
undotted-output covariants have zero coefficient in this component.

This approval is restricted to the leading zero-added-derivative mixed
source considered here. Higher coupling orders, other sources and the
complete two-loop Noether charge require further calculations.
