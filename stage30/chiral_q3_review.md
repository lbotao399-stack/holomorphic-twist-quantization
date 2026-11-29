# Independent review of the ordinary three-loop source family

This review checks `q3_source_selfenergy.md` directly from its original
propagators, connected graphs, and Feynman-parameter integrals.  It does
not identify that ordinary source family with the full supersymmetry
charge.  The source momentum is zero and the two external momenta are
\(p,-p\), with \(p^2>0\).

## Majorana sewing and ordering

The action weight is \(e^S\), the negative Clifford convention is
\(\slashed k^2=-k^2\), and the original propagator is
\(-i\slashed k C_d^{-1}/k^2\).  Thus

\[
\left(-i\frac{\slashed k C_d^{-1}}{k^2}\right)
(-iC_d\slashed k)
\left(-i\frac{\slashed k C_d^{-1}}{k^2}\right)
=-i\frac{\slashed k C_d^{-1}}{k^2}.
\]

The scalar multiplier of a complete one-loop self-energy is positive;
the strict counterterm contributes its negative pole.  Two successive
insertions are ordered along a propagator.  Their coefficient is one,
as follows by expanding the inverse original quadratic kernel, without
an additional factorial.  The direct and crossed source Wick pairings
keep their original opposite signs and all original colour contractions.

## Proper subgraphs

Every placement has seven vertices and nine internal edges, consisting
of six fermion and three vector edges.  Its loop number is three and its
overall superficial degree is zero.  There are exactly two proper
ultraviolet subgraphs: the two original fermion/vector self-energy
bubbles.  A cycle passing through the source and through only part of
the remaining graph has negative superficial degree.  A union joining
the two serial bubbles by a bridge is reducible and is not an additional
one-particle-irreducible subgraph.  The proper forests are the empty
forest, either individual bubble, and their joint forest.  This gives
four forests per placement, twelve in all.

## Independent outer integral

For \(r=0,1,2\), directly combine the denominators of

\[
\int\!\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_Mk_N}{(k^2)^{2+r\epsilon}(k-p)^2}.
\]

After shifting the loop momentum and evaluating the parameter beta
integrals, the metric coefficient, with the common radial powers and
\(1/(16\pi^2)\) suppressed only in this displayed comparison, is

\[
\frac{\Gamma((r+1)\epsilon)\Gamma(2-\epsilon)
       \Gamma(1-(r+1)\epsilon)}
     {2\Gamma(2+r\epsilon)\Gamma(3-(r+2)\epsilon)}.
\]

The coefficient of \(p_Mp_N/p^2\) is

\[
\frac{\Gamma(1+(r+1)\epsilon)\Gamma(1-\epsilon)
       \Gamma(2-(r+1)\epsilon)}
     {\Gamma(2+r\epsilon)\Gamma(3-(r+2)\epsilon)}.
\]

These agree with the original family implementation, including their
dependence on external hatted momentum.  At \(r=0\), they are respectively
one quarter and \(\epsilon/2\) times the exact ordinary scalar bubble.
The \(r=2\) integral has a common convergence strip
\(0<\epsilon<1/3\); its pole can be continued without introducing an
auxiliary infrared mass.  Contracting the complete Majorana numerator
with these two tensors reproduces the open tensor structure in the
family calculation.

## Scope

No missing proper forest, extra ordering factorial, or opposite
Majorana sewing sign was found.  The hatted tensor has to remain open
through pole subtraction: its \(-2\epsilon\) identity contribution
multiplies the metric simple pole and contributes to the finite term.
This verification concerns the stated ordinary source family.  It does
not supply the other ordinary graphs, action-breaking insertions,
classical partner, finite source normalization, or current matching
required for a complete \(Q_3\).
