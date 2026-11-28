# Independent review of the lowest-coupling source counterterms

I reviewed the parent-owned 97-check packet
[two_loop_source_low_order.py](two_loop_source_low_order.py) against its
stated original completed \(f^Af^Bf^C\) source, through one rigid
supersymmetry ghost.  The vanishing statement at one loop and coupling
degrees zero and one is sound in the declared zero-finite-source
prescription.

## Exhaustive valence count

At coupling degree zero, the free source has three field slots.  A
one-loop self-contraction leaves **one** external field.  The program's
general species census fixes two external fields and therefore does not
enumerate this free case.  Its separate identity for the two contracted
original linear field strengths covers that case directly: their vector
contraction vanishes as a full momentum polynomial.  The same identity
applies when the remaining source field is the original gaugino
antifield.

At coupling degree one, the possibilities are a three-slot source and
one cubic action vertex, or a four-slot nonlinear source alone.  In both
cases a one-loop one-particle-irreducible graph leaves exactly two
external fields.  The species census therefore has the correct
external valence for all these cases.  Original antifields have no
propagator.  The gauge-fixing rigid-ghost mixing may appear at most once
at this ghost degree, and its possible species matchings fail the
one-particle-irreducible condition.  A linear antifield action vertex has
only one propagating field leg and creates a bridge.

## Full tensors and outer hatted momentum

The complete three-vector action vertex, with its original structure
constant retained, reduces the two-field-strength bubble numerator to
the displayed multiple of

\[
 k\cdot\frac{\delta f_{\mathrm{lin}}(p)}{\delta V(p)}
 \frac{\delta f_{\mathrm{lin}}(p)}{\delta V^\rho(p)}.
\]

The barred vector integral is a scalar function of the barred and hatted
external invariants times \(\bar p\).  The original field-strength
transversality then gives zero.  A hatted external vector index instead
contracts the two field-strength vectors, which are mutually null.

For the original gaugino-antifield supersymmetry vertex, the antisymmetric
barred Clifford bivector contracts a barred rank-two integral.  After
the two field-strength matrices are attached, this integral consists
of their null metric contraction and the symmetric outer product of
the same original field-strength vector.  Both terms vanish against the
bivector.  The certificate retains all 16 original spinor entries.

These statements hold with unrestricted hatted outer momentum in the
scalar denominators.  Neither argument sets that momentum to zero,
contracts the external spinor with a selected state, or uses a field
equation.  Consequently the zeros precede Laurent expansion.

## Consequence and boundary

All pole, finite and positive-\(\epsilon\) coefficients of these ordinary
source counterterms vanish at coupling degrees zero and one.  A
one-loop bulk counterterm begins at coupling degree two.  Its bracket
with the ordinary one-loop source counterterm therefore has no
coupling-degree-three term:

\[
 \left.
 (S_{\mathrm{ct}}^{(1)},\delta\mathcal O^{(1)})
 \right|_{g^3,\;\text{rigid ghost degree}\leq1}=0.
\]

This review does not remove the higher-coupling ordinary source
counterterm, its bracket with the dimensionally regulated classical
action, the classical-partner counterterm, or their finite evanescent
contact terms.  Those are precisely the remaining identification needed
before a complete graph preparation can be called the restored \(Q_2\).
