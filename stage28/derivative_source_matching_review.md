# Independent review of the cubic-source matching

I independently checked the source-basis, pole-extraction and remaining
graph arguments in
[chiral_source_matching.md](chiral_source_matching.md), including its
equation (7).  They close the source/partner gap for the declared
zero-derivative cubic field-strength source, leading \(g^3\) coefficient,
one rigid supersymmetry ghost and antifield-degree-zero
\(\bar\lambda,V\) output.

## Ordinary source poles

The dimension, ghost, parity and Lorentz bounds use the full constant
chiral supersymmetry ghost.  At one-loop degree \(g^2\), the three-field
ordinary source pole can contain only \(VVV\) with three barred
derivatives, or \(\xi\lambda^\ddagger VV\) with two.  At two-loop degree
\(g^3\), the corresponding two-field families are \(VV\) with four
barred derivatives and \(\xi\lambda^\ddagger V\) with three.

Each family saturates its maximal undotted spin.  Replacing one of the
listed vectors or derivatives by a hatted one lowers that maximum and
cannot produce the source representation.  The enumeration also
includes the ordinary ghosts, nonminimal pair, auxiliary field and
their antifields.  Thus the exclusion is not an assumption about
physical on-shell states.

With no free hatted vector or derivative, the single antifield/rigid
spinor bilinear has only a scalar fully contracted hatted Clifford
word in the stated regular metric/Clifford basis.  That scalar belongs
to the Laurent coefficient.  An independent hatted Levi-Civita tensor
or inverse-dimensional redefinition would change the specified basis
and scheme; neither is part of the original calculation.

The dimensionally continued variation therefore first creates an
**open** hatted derivative or vector word.  It does not create a closed
dimension trace from these ordinary source poles.  With the declared
common coupling and scale factors outside pole extraction, its
coefficient map has no additional positive-\(\epsilon\) term.  Complete
minimal pole extraction consequently commutes with that map, for both
simple and double poles.  Taking the complete one-loop source
quantum-action-principle identity then gives the source-pole identity
in equation (7), with the singular bulk bracket included.

## Finite evanescent continuation

The hatted-derivative remaining graph vanishes for any allowed barred
derivative polynomial.  The even-hatted numerator ends in either
complete original row

\[
\sum_\mu[C\gamma^\mu]_{\lambda_-,a}\sigma^\mu_{+\dot b}=0,
\qquad \dot b=\dot+,\dot-.
\]

The other branch is odd in the hatted loop momentum.  No field equation
is used.

For the hatted-vector two-site term, saturation of the undotted weight
and the unique dotted singlet force the displayed momentum wedge.
Two derivatives on the same momentum vanish by antisymmetry.  All
other fully contracted hatted words change only its scalar coefficient.
The full remaining Clifford contraction is

\[
\sum_m\hat\gamma^m
(\bar{\slashed k}+\hat{\slashed k})\hat\gamma_m
 = (d-4)\bar{\slashed k}+(d-6)\hat{\slashed k}.
\]

The barred part has zero Gaussian mean because the two mean momenta
are parallel.  Its covariance is the same complete null-plane row.
The hatted part is odd.  This proves the remaining graph zero for
formal \(d-4\); the eight- and sixteen-dimensional matrix checks are
independent replays of the algebra, rather than an extrapolation from
two dimensions.

An ordinary source subloop with the actual evanescence outside it is
also covered: its barred maximal-spin tensor can change the scalar
momentum weight but cannot remove the null-plane row in the remaining
evanescent bubble.  The separately calculated action-breaking
counterterm basis covers the remaining breaking subloops.

## Partner and scope

Gauge-partner graphs containing the rigid-ghost gauge-fixing mixing
need not vanish separately.  The proof correctly cancels them as the
identical renormalized partner insertion on the two sides of the exact
source identity.  Together with the reviewed low-order source zero and
the ordinary/finite/action-breaking bulk results, this removes the
remaining terms in the two-loop source expansion.

The fresh complete original graph replay has separately passed:
341 exact representatives, no checkpoint amplitudes, and a
byte-identical complete audit.  Its poles, finite terms, six unreduced
colour factors and every original output entry are therefore the
specified component of the recovered two-loop source differential in
this scheme.  This review does not establish a complete Noether
current or extend the result to other source words, derivatives,
coupling degrees or antifield outputs.
