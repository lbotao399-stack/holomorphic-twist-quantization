# Outgoing ordinary Ward insertions: fixed exterior colors

The legacy outgoing rigid and gauge evaluators passed the color tuple to
the three-exterior-leg helper. That helper associated it with the
five names `A B C D E`. The higher-valence outgoing evaluator uses
`A B C D E F` or `A B C D E F G`. In the old higher-valence runs the
missing physical exterior colors were summed as if they were dummy
indices. This is not a change of basis, an evanescent subtraction, or a
finite local counterterm.

The outgoing evaluator now pins the complete color tuple, preserving
the separate trace over the two input colors when requested. The raw
Wick, UV, and fragment journal signatures have been changed so that
old projected data cannot be reused. Rigid and gauge angular-versus-
simplex agreement in the old run did not test the exterior color
projection: the two methods shared the wrong weight.

At the fixed five-field SU(2) probe the last two vector colors are
1 and 2, respectively. A contraction with the factor
`delta(F,G)` was previously counted as 3 and must be zero.
The [weight receipt](outgoing-exterior-color-regression.json) gives
both the six- and seven-color negative controls and 972 exact
five-color regression checks.

## Independent endpoint control

For the cubic source component with one exterior gluino and two
vectors, the two linear variations plus the cubic Majorana equation
of motion at the source equal the outgoing rigid insertion. This was
checked coefficient-by-coefficient for every SU(2) input and exterior
color, every polarization component, and every degree-two momentum
monomial. The [tensor receipt](g5-source-endpoint-full-tensor.json)
covers 1,213,056 exact Gaussian-dyadic coefficients.
The [symbolic-color tensor replay](g5-source-endpoint-universal-color.json)
also verifies the same identity coefficient by coefficient in the ten
formal delta-times-structure-constant tensors, with no SU(2)-specific
relations. It checks 49,920 Gaussian-dyadic coefficients at this
cubic source vertex, not the full loop at general color.

In the original fixed kinematic probe, the [barred cut replay](g5-endpoint-factorized-cuts.json)
uses independently factorized color and Lorentz slot tensors, with the
gluino attached directly to the source and explicit exterior vector
colors. Each of the four previously nonzero endpoint-only box labels
is zero in this replay. The receipt preserves the preceding nonzero
values as negative controls. This box test covers that source
endpoint class; it does not prove the full corrected ordinary Ward
sum or a complete one-loop differential.

## Why the previous order-four probe survives

Each ordinary SU(2) color contraction is assembled from the invariant
Kronecker tensor and structure constants. Flipping the signs of any
two of the three adjoint axes is an automorphism. Internal color
indices occur twice, so the contraction vanishes unless the three
external color multiplicities have the same parity. In this count,
both input colors are included among the exterior color indices.

The already-fixed colors `A B C D E = 1 2 1 2 3` have multiplicities
`(2,2,1)`. With six color indices, all three multiplicities must be
even. The only supported value of the last color is `F=3`, which is
precisely the original order-four probe. Summing that last index
therefore did not change this particular probe. This does not protect
arbitrary order-four color assignments.

With seven color indices the multiplicities must instead all be odd.
Both `(F,G)=(1,2)` and `(F,G)=(2,1)` are supported. Hence the old
order-five projection added a second color component to the one
requested. The [elementary selection-rule check](su2-exterior-color-support.json)
verifies both statements directly from the elementary invariant tensors.
For the four endpoint boxes, a [second independent cut replay](g5-endpoint-factorized-cuts-swapped.json)
fixes the reversed pair `(F,G)=(2,1)` without permuting momenta and
polarizations. It reproduces all four formerly nonzero coefficients
exactly. The originally requested component `(1,2)` is zero and the
entire legacy contribution is in the reversed color component.

**Superseded:** do not use the old order-five outgoing rigid or gauge
numbers, or an assembled Ward result that used them, for the
requested fixed colors. Old integrals remain reproducible arithmetic
tests on the summed projection. The correction does not change the
independent primitive marked calculation or the support-based
separation of genuine full insertion transfer from norm aliases.
