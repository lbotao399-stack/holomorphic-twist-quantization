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

In the original fixed kinematic probe, the [barred cut replay](g5-endpoint-factorized-cuts.json)
uses independently factorized color and Lorentz slot tensors, with the
gluino attached directly to the source and explicit exterior vector
colors. Each of the four previously nonzero endpoint-only box labels
is zero in this replay. The receipt preserves the preceding nonzero
values as negative controls. This box test covers that source
endpoint class; it does not prove the full corrected ordinary Ward
sum or a complete one-loop differential.

**Superseded:** do not use the earlier fixed-projection outgoing rigid
or gauge numbers at orders four and five, or any assembled Ward
values that used them, as physical values. Reductions of the old
integrands remain reproducible arithmetic tests, not checks of that
physical projection. This correction does not change the independent
primitive marked calculation or the support-based separation of genuine
full insertion transfer from norm aliases. The corrected outgoing
integrals and the revised remainder are still being evaluated.
