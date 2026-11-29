# Independent review of the ordinary barred-gaugino pair source gate

The bounded claims in
[two_loop_barlambda_pair_source.md](two_loop_barlambda_pair_source.md)
are approved. The exact program was independently replayed and its
165-check certificate is byte-identical. This review concerns the
ordinary one-loop source, its full coloured gauge partner, and the
specified rank-three two-vector pole. It does not identify the
remaining two-loop source maps.

## Complete open bubble

The two-denominator shift uses the full barred and hatted external
momentum. The averaged numerator follows from the exact Clifford
relations

\[
\sum_N\gamma_N\gamma_M\gamma_N=(d-2)\gamma_M,
\qquad
\slashed p\gamma_M\slashed p=p^2\gamma_M-2p_M\slashed p.
\]

The three-form part vanishes because its two momentum arguments
coincide, or because the covariance contracts two antisymmetric
indices. The remaining one-gamma matrices have zero complete source
matrix element: the barred gamma has the wrong original chirality
block, and the hatted gamma gives the antisymmetric rank-one bilinear
between the same commuting hatted spinor.

The resulting zero is meromorphic and precedes the parameter and
radial integrations. It therefore proves both the pole and finite
zero, with arbitrary subgraph-external hatted momentum. Each Majorana
attachment satisfies this statement independently of its colour and
Wick coefficient. The negative control with a nonzero unintegrated
rank-three word confirms that a trace replacement was not used.

The other actual one-loop, order-\(g\) source family has an external
gaugino antifield, a gauge-antifield vertex and the rigid
antighost-gaugino mixing. Its adjacent full slash cancellation is
valid before integration. The remaining original source row
annihilates the rigid spinor. No open external antifield component
was discarded.

## The coloured ordinary gauge Ward coefficient

The source is not gauge invariant. Both original colour rotations in
its classical partner must remain. At one loop, take the pole of the
ordinary gauge identity and select its order-\(g^2\), one-ghost,
one-vector coefficient:

\[
\left[
 (S_{\rm gauge},\delta\mathcal O^{(1)})
 +(S_{\rm ct,gauge}^{(1)},\mathcal O_d)
 -\delta P_{\rm gauge}^{(1)}
\right]_{g^2,cV}=0.
\]

Here \(\mathcal O_d\) is the original barred-gaugino pair, and
\(\delta\mathcal O^{(1)}\), \(\delta P_{\rm gauge}^{(1)}\) denote
their one-loop pole counterterms. The ordinary gauge operation is
exact in the declared pure-SYM BMHV prescription. It acts on the
colour and field variables without closing an unresolved hatted
spinor word, so pole extraction does not require a
dimension-dependent Clifford reduction.

Every term that could prevent transversality is accounted for:

1. The classical partner already carries one power of \(g\).
   Its only order-\(g^2\) one-loop ghost/vector graph has the source
   ghost external and the original gaugino-vector bubble. That bubble
   is zero for arbitrary full momentum. A source ghost entering a
   ghost vertex would leave a fermion self-edge and a bridge, and is
   excluded by the exact connected one-particle-irreducible census.
   This argument keeps both free source colour labels.
2. The bulk-counterterm antibracket with the original pair necessarily
   leaves at least one of its fermion fields. It cannot give the
   selected ghost/vector coefficient with no external fermion.
3. The nonlinear gauge variation can turn a lower one-vector source
   pole into this coefficient only from order \(g\). The complete
   order-\(g\) source census is zero. Free antifield vertices with
   their antifield external have a single internal edge and are
   bridges; the original nonminimal free pair does not circumvent
   this condition.
4. At order \(g^2\), the full dimension, parity, ghost and spin
   superset has twelve two-field families for dotted spin zero and
   three for dotted spin one. Except for two fermions and the
   explicit rank-three two-hatted-vector candidate, every bosonic,
   ghost, nonminimal and antifield family has one available hatted
   index. Its original source has only one open fermion path.
   Internal metric contractions reduce it to the same zero
   rank-one constant-state bilinear. This includes the possible
   \(cV_{\rm hat}^{\ddagger}\),
   \(V_{\rm hat}\bar c^{\ddagger}\),
   \(cD^\ddagger\), \(cB^\ddagger\), and \(c\bar c\) alternatives.
   Thus their equation-of-motion or nonminimal variations cannot
   supply an unlisted ghost/vector term.
5. The two-fermion source counterterms stay fermionic under the
   ordinary gauge operation. Positive rigid-ghost degree also
   cannot enter this rigid-degree-zero identity.

These exclusions justify homogeneous transversality in both
independent full incoming momenta. They do not assume that a
coloured source itself is BRST closed.

The remaining local rank-three kernel has one derivative, hence is
linear in the two independent vector momenta. Contracting its first
vector index with the first momentum removes the term containing
that same momentum and tests the other coefficient. Contracting
the second vector index with the second momentum tests the first
coefficient. The formal three-form and independent momenta make
both tests nonzero before setting either coefficient to zero.
Both coefficient tensors therefore vanish separately for every
assignment of the original colour indices. A Lie trace, Jacobi
relation or state choice is unnecessary.

## Scope of the conclusion

The packet proves the full open order-\(g\) one-vector source zero
and excludes the stated order-\(g^2\) rank-three two-vector source
pole. Its source/partner reasoning has no unaccounted ghost,
antifield or nonminimal term in the selected Ward coefficient.

The ordinary two-fermion poles, positive-rigid-degree source
counterterms, finite continuations and complete two-loop
action-breaking sums remain outside this gate. The independently
verified original rank-three numerator in
[two_loop_remaining_obstruction.md](two_loop_remaining_obstruction.md)
therefore remains a separate part of the unfinished calculation.
