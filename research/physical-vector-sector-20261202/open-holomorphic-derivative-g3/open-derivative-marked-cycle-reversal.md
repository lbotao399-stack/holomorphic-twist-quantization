# Reversal of primitive marked cycles

The source stays at vertex zero. Reverse the list of ordinary
vertices and, at every vertex including the source, exchange the
two chosen cycle slots. Leave the local slot order, differentiated
input site, tensor indices and exterior-leg assignment untouched.
This bijection maps an ordered cycle row to its reverse, with the
same source order, external color labels and polarizations.

The ordinary vertices are Grassmann even, so reversing their order
as blocks does not change the Wick sign. Reordering the contracted
pairs also has no effect. Exchanging endpoints of an internal line
does change the Wick sign for an odd field, but the graded transpose
of the propagator obeys
`G_ij(p) = (−1)^(|i||j|) G_ji(−p)`.
The two endpoint signs compensate. This applies to both the barred
and hatted numerators of the Majorana propagator. The boson line has
no endpoint sign. Every local momentum is the same after identifying
the momenta of the same named slots; the cycle integration variables
are related by a translation and reversal. Dimensional regularization
preserves this change of variable. In particular the g⁵ logarithmic
residue is unchanged, with all hatted contractions retained.

Thus the two ordered rows have identical contraction counts and
integrals, including the universal factor of one half. The replay
with `--pair-reverse` computes one representative when neither row
was previously computed, but still emits both ordered rows with their
original coefficients and weights. Palindromes are emitted only once.
The full direct mode remains available by omitting this option.

At g⁴ the independent complete raw receipts agree under reversal in
all 65 rows, reconstructible from 44 representatives. At g⁵ the
reversal pairs 157 ordered rows into 96 representatives. This is a
graph-enumeration reduction; it supplies no value for a row whose
representative has not been integrated.
