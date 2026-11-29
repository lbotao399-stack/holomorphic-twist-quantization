# Independent review of the ordinary pair-source counterterm

Reviewer: parent research agent, independent of the agent that wrote
`source_pole.py`. This is an internal AI review, not an external referee
report. The review concerns the original ordinary one-loop source vertex;
it does not certify the full restored supercharge.

## Scope and graph completeness

The source has two gaugino legs, the output has two gaugino legs, the loop
degree is one and the coupling degree is two. A connected one-particle-
irreducible graph cannot leave one source leg external: the remaining
source edge would be a bridge. The two cubic vertices must therefore
provide four gaugino endpoints. Of the renormalizable original vertices,
only two gaugino-vector vertices meet that requirement. Two matter Yukawa
vertices provide only two gaugino endpoints; a superpotential vertex has
none. There is no original four-gaugino contact vertex at this order.

This proves completeness of the stated output block. It does not exclude
other source-output species, rigid-ghost insertions, finite source
renormalizations, or the field-normalization changes required when this
vertex is used to normalize a physical charge.

## Coefficient and Majorana orientation

The two action vertices each contribute the original factor one half.
The expansion in two identical action vertices contributes a further
factor one half. Thus each of the sixteen labelled contractions begins
with one eighth. The two source propagator momenta are opposite. Their
relative momentum sign cancels the product of the two propagator phases.
Since the complete original vertex satisfies
\((C_d\gamma_M)^T=C_d\gamma_M\), reversing which Majorana endpoint is
internal does not permit an additional sign or a four-dimensional
chirality shortcut. The literal Wick and colour permutation leaves eight
positive direct-channel terms and eight negative crossed-channel terms.

The ultraviolet radial coefficient is independently fixed by

\[
\int_k\frac{k_N k_P}{(k^2+m^2)^3}
=\frac{\delta_{NP}}4\int_k\frac1{(k^2+m^2)^2}.
\]

It gives one quarter of the full two-gamma tensor, before the colour
exchange. The relative minus sign of the crossed term also makes the
complete answer antisymmetric in the two output fermions. Exchanging the
two source colour-spinor slots exchanges the direct and crossed tensors
and gives the required source antisymmetry.

## Dimensional subtraction

The identity

\[
\sum_{m,n}\Gamma^m\Gamma^n\otimes\Gamma_m\Gamma_n
=(d-4)1\otimes1+
\sum_{m,n}\Gamma^{[m}\Gamma^{n]}
              \otimes\Gamma_{[m}\Gamma_{n]}
\]

is an open-tensor identity, not a value assigned to a spinor state. In a
regular open basis, the first term multiplied by the residue factor is
\((d-4)/(4\epsilon)=-1/2\), so it is finite. The second term is a source
pole and must remain in the counterterm. The rank-one tensors from the
mixed barred/hatted gamma directions must remain as well.

This distinguishes strict minimal subtraction from subtracting the full
dimension-dependent numerator divided by epsilon. The latter would add a
finite source term. It is a different prescription and changes subsequent
finite answers unless its matching is also carried through.

The physical external-state calculation is a separate consistency check.
It is not used to define the open counterterm. The retained rank-two word
can acquire a third gamma from its cograph and generate the rank-three
state tensor required by the outstanding two-loop source graphs.

## Decision

The stated source-vertex pole and its open Clifford completion are
accepted in the original action conventions and declared strict
minimal-subtraction basis. `source_pole.py --check` reproduces the stored
certificate. The result closes this two-fermion source block, but does
not close the rigid-degree-one source block, finite source/partner
normalization, or the complete two-loop sum.
