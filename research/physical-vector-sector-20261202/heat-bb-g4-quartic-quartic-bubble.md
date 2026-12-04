# Physical heat-kernel bb: the order-g⁴ quartic-quartic bubble

This is a single source-containing one-loop family in the unsplit
physical standard gauge. The vertices are the quartic source
\[
-\frac{g^2}{4}\operatorname{tr}([V_{+\dot1},V_{+\dot2}]^2)
\]
and the quartic gauge action
\[
-\frac{g^2}{4}\sum_{\mu,\nu}\operatorname{tr}([V_\mu,V_\nu]^2).
\]
Both use vectors only. Every marked contraction therefore vanishes
individually for any color algebra. The ordinary graph has weight
\(-1/2\) for the two parallel edges and one bulk insertion. Both
physical vector propagator numerators reduce to the Euclidean
Cartesian contraction, with the common propagator sign squared.
With no momentum dependence in either vertex numerator, the
two-edge scalar logarithm has coefficient one.

The ordinary calculation labels all four external packets and sums
the six choices of the two at the source. On commuting exterior
colors it vanishes even though individual assignments need not.
For commuting colors the unmarked Lorentz polynomial of the
assignment \((ij\mid kl)\) is a common color factor times
\(W_{ik}W_{jl}+W_{il}W_{jk}\), where
\(W_{ij}=V_{i,+\dot1}V_{j,+\dot2}-V_{i,+\dot2}V_{j,+\dot1}\).
The metric term in the bulk Cartesian Hessian does not contribute
because the source covectors projecting to \(V_{+\dot a}\) have
zero mutual Euclidean pairing. The other color factor is the same
for all assignments because the four exterior adjoint actions
commute. Each pair partition occurs twice; the three partition
polynomials cancel using \(W_{ij}=-W_{ji}\).

The independent exact replay directly expands both commutator
traces and contracts the two vector lines in the matrix-unit basis
of \(\mathfrak{gl}_2\). It also finds a compact result for the
**noncommuting** exterior tensor in that basis: after removing the
powers of \(g\), the ordinary log tensor is **\(-16\) times the
quartic tree source tensor**, in \(g^4/(4\pi)^2\) units for the log
and \(g^2\) units for the tree. This is checked on every Cartesian
polarization and every exterior matrix-unit assignment
(\(4^4\cdot4^4=65{,}536\) coefficients, 5,184 nonzero). The
matrix units and Cartesian vectors are bases, so multilinearity
extends this check to arbitrary exterior colors and vectors in
this \(\mathfrak{gl}_2\) realization. No identity for a general
color algebra with noncommuting inputs is asserted.

For a sign check, two \(V_0\) and two \(V_1\) packets, all with
\(H=\operatorname{diag}(1,-1)\), give \((-32,16,16,16,16,-32)\)
in source-pair order \(12,13,14,23,24,34\). Giving the \(V_0\)
packets color \(E_{01}\) and the \(V_1\) packets color \(E_{10}\)
instead gives \((-4,-6,-6,-6,-6,-4)\). Their sum \(-32\)
is \(-16\) times the tree coefficient \(2\).

The statement is about the UV logarithm of this family only. Its
finite, ordinary momentum-space form factors have different
bulk-pair transfers and are not determined by the sum of log
coefficients. In particular the result does not imply a vanishing
finite Cartan form factor or a complete order-\(g^4\) Ward row.
