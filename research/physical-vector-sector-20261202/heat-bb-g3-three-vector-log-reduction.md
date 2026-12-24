# Ordinary UV logarithm of the three-vector input

Work in the physical, unsplit standard heat gauge at zero ordinary and
rigid ghost degree. The source is the historical
`tr((lambda_H^{ddagger-}+(i/2) f_{++})^2)`. Its cubic pure-vector
piece is
\[
-\frac{g}{2}\operatorname{tr}\bigl([V_{+\dot1},V_{+\dot2}] f_{++}^{\rm lin}\bigr),
\qquad f_{++}^{\rm lin}=\partial_{+\dot1}V_{+\dot2}-\partial_{+\dot2}V_{+\dot1}.
\]
The ordinary three-vector logarithm is \(-3C_{\rm adj}\) times this
tree component, times \(g^2\log(L/t_{\min})/(4\pi)^2\).

## Local tensor reduction

At zero rigid ghost the unmarked standard covariance and bulk vertices
are ordinary rotation-invariant. The free propagator is obtained from
the ordinary scalar gauge fixing; no fixed dotted spinor enters.
In the logarithm of a local dimension-four three-vector insertion
there is one derivative. The source has undotted highest weight two,
so the three vector factors and the derivative, each of undotted
weight at most one half, must all carry the plus index. Dotted indices
must be paired invariantly.

The source bilinear uses the invariant metric, and all cubic and
quartic color vertices resolve into metric contractions of structure
constants. In any connected one-loop three-point color graph the
resolved trivalent graph has three nodes, three internal edges, and
one cycle; a possible tadpole trace vanishes. The two-node cycle is
the adjoint Casimir, and the three-node cycle is a trace of three
skew adjoint actions and equals half the trace of one action times a
commutator of the other two. Each leaves a single structure constant
times (C_{
m adj}). No independent symmetric three-color tensor
is supplied by these graphs.

For a fixed position of the derivative the two undifferentiated
vector fields commute as coordinate functions, so their tensor,
paired with the antisymmetric color factor, is antisymmetric in their
dotted indices. In two dotted dimensions it is proportional to the
antisymmetric invariant tensor; the derivative and the differentiated
vector then pair through the same invariant. This gives the local
cubic tree tensor, without integration by parts or zero source
transfer. The proportionality is therefore fixed by the computed
three-vector packet with two (V_1) fields, whose coefficient is
(6(d(p_1)-d(p_2))), where (d(p)=ip_0-p_3). Its tree coefficient
with (g) removed is (-(d(p_1)-d(p_2))/2). In the historical
matrix normalization (C_{
m adj}=4), so their ratio is
(-12=-3C_{
m adj}). The same reduction applies per simple factor.

## Checks and scope

The rotated input (V_1(p_1),V_2(p_2),V_0(p_3)) at exterior colors
(E_{01},E_{10},E_{00}) tests the result without imposing a relation
on the momenta. The free (V_1) and (V_2) coefficients into
(barred gaugino dotted 2) are (-1) and (-i), respectively.
The latter acts on the ordinary rotated log
(-6i(d(p_1)-d(p_2))). Consequently the two pure-vector predecessors
together give (-12(d(p_1)-d(p_2))) in the varied ordinary log,
before the sign of the counterterm.

The dimensionless coefficient (-3C_{
m adj}) agrees with the
separately calculated [BMHV incoming three-vector bare pole/tree
ratio](bmhv-bb-full-renormalized.md), after removing
(g^2/(4π)^2) and each scheme's own UV divergence. This is a
comparison of UV residues, not an identification of regulators or a
result on finite terms. Other incoming fields and antifields, the
nonlinear variation of the lower source, and the outgoing and bulk
Ward terms are separate.

The exact rotated replay checks all fifteen topology and attachment
entries against (-i) times the corresponding entry of the unrotated
packet, not only the sum. The compressed evidence retains every term
of loop degree four or five entering the rotated box UV log (lower
loop degrees have zero double Laplacian). To replay, unpack
`loop_degree_4_and_5` as the named JSON files in
`stage31/oneloop/out` with the prior triangle and bubble records, then
run `assemble_box_input_vector_log.py --rotated`.
