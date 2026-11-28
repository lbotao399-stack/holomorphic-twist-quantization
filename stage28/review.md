# Internal audit of Stage 28

The following scope decisions are part of the results. Passing an
algebraic certificate is not evidence for an uncomputed physical graph.

## Derivative calculation

The radial factor follows directly by cancelling
\(\Gamma(t+2-\epsilon)/\Gamma(2-\epsilon)\) against the exact
angular denominator. The resulting pole contains every nonnegative
power of the shifted denominator polynomial. This repairs the earlier
specialization to a null external momentum plane.

The all-word bound follows from the zero inner product of any two
original \(\sigma^\mu_{+\dot a}\) derivative vectors. Derivatives
introduced by the generating exponential must pair with barred loop
momenta already in the original numerator. The code checks the maximum
such degree separately on every nonzero evanescent branch. The local
four-dimensional Fierz identity is checked before attaching propagators;
an accidental cancellation of pole residues with different tensor ranks
is not used to discard their finite parts.

Independent review caught two substantive issues: a sign in the second
cross-colour term of the displayed barred-gaugino formula, and an
incorrect claim that antifield counterterms cannot contribute to
antifield-free outputs. The full exact arrays fixed the former. The
latter was resolved by the explicit, attainable simultaneous finite
normalization in [finite_normalization.md](finite_normalization.md).
Its determinant is nonzero, it preserves the full restored master
equation, and it leaves other antifield coefficients unfixed. All
one-site equation-of-motion tensors remain in the final answer.

The proof also enumerates source vertices with two powers of the
coupling. Their only one-loop contraction at the requested degree is a
coefficientwise massless tadpole and is zero. Ghost and auxiliary output
exclusions use actual field species and one-particle irreducibility.
They are not restrictions imposed on a nonzero output tensor.

The independent derivative review has a separate author and appears in
[derivative_review.md](derivative_review.md).

## Complex matter calculation

The hatted axial gauge interaction vanishes as a Grassmann polynomial,
whereas the hatted kinetic term does not. Keeping this distinction
produces the ordinary gauge-breaking insertion. The raw supersymmetry
triangle contains a transpose trace and is basis dependent. An
independently calculated ghost–gaugino triangle fixes the local source
correction; only their sum has the invariant representation trace.

The original source ordering matters. Review corrected the sign of the
displayed vector breaking term when its fermions were rewritten from
the executable order to the order used in the text. The code and its
independent Clifford calculation already used the consistent ordering.

The separate Clifford calculation retains all original spinor entries
and tests matrix-unit colour inputs, so its bilinear colour identity is
not inferred from a single representation. The hatted-dimension
dependence is proved from the numerator's degree and its contractions;
the explicit integer-dimensional matrices are independent checks, not
a numerical fit in dimension.

The finite bulk-antifield exclusion was rechecked on the completed
source itself. Every allowed local antibracket retains a matter field,
so no uncomputed bulk coefficient can alter the pure two-gaugino or
ghost–gaugino output at this order. The source is not assumed closed
when the antichiral superpotential is nonzero. Its actual classical
partner is included in the species census.

The ordinary gauge restoration is proved through coupling degree two.
The noninvariant transpose-trace polynomial also has higher-coupling
gauge variations. Their cancellation and the other matter-pair outputs
remain open and receive no additional score.

## Recovery and two loops

Review found that a formal geometric inverse of an ordinary
one-particle-irreducible insertion map would have the wrong domain:
ordinary insertions are generally nonlocal. The final argument uses
the triangular Ward equation and reconstructs its local result before
the next insertion. The ordered inverse is used only for actual finite
local source endomorphisms. The executable rejects missing input
orders rather than treating them as zero.

The full bare action breaking includes the quadratic bracket of the
one-loop counterterm with itself. A formula valid for an antifield-free
Abelian counterterm action is insufficient for this supersymmetric
problem. The open Clifford implementation and the two-loop masters
agree on the sign of the rank-two contraction; the pure algebraic
double-pole finite term and the subtracted integral's finite term are
different objects and are not equated.

The nested integrals were checked both by consecutive exact Gamma
integrals and by their simultaneous Gaussian covariance. Their
subtracted hatted-momentum coefficients have no remaining scale
logarithm. Renormalizing after a full internal hatted contraction and
contracting an already renormalized open tensor can differ by a finite
term; the integral packet specifies which prescription is used.

The genuine breaking-source two-loop cancellation retains its nonzero
open hatted nested numerator until the complete outer integral. The
primitive vector cancellation is an identity in unrestricted external
momenta and independent Gaussian means and covariances. Its rank-five
word is eliminated only by the complete final antisymmetric Gaussian
contraction. The graph census records every proper source subgraph
candidate. This bare-family zero is not promoted to a full renormalized
supercharge result.

The nonzero [primitive source graph](two_loop_primitive.md) is checked by
an independent analytic reduction of every original tensor entry. Its
convergent projective coefficient is exactly \(1/96\), with the
original \(-g^3/48\) labelled Wick factor. The other original tensor
has a source subdivergence; its cutoff constant is not called a
dimensional finite part. The [independent review](derivative_forest_review.md)
checks the Schwinger matrix, means, exponent, Jacobian, beta integrations
and all 32 entries of the two resulting tensors.

The subsequent [complete source forest for that graph](two_loop_source_forest.md)
retains its nonzero open hatted one-loop pole and the finite hatted
tail before their outer sewing. The other source triangle has an
identically zero open ultraviolet tensor, and the remaining source
cycle has a scaleless original massless tadpole. The dimensional
projective integral and the finite lower-insertion term cancel their
nonlocal logarithms exactly, leaving finite coefficients \(19/864\)
and \(1/96\) in the stated prescription. These are coefficients of
one labelled contraction; no source/vertex multiplicity or complete
physical supercharge coefficient is silently assigned to them.

The four-tensor Lorentz classification is a theorem about the complete
local restored coefficient. It cannot fit an unsubtracted nonlocal
amplitude. Its extraction retains both equation-of-motion structures,
all sixteen original entries and every unreduced colour tensor. A
gaugino on-shell calculation cannot determine two of its coefficients.

The full open vector and ghost subcounterterms were derived from the
original gauge, ghost and Majorana numerators before any external index
specialization. Their separate original-Wick comparisons check the
ordinary loop factors and signs. The auxiliary-mass calculation retains
the quartic tadpole and supplies line-dependent mass coefficients; the
common-mass result is not reused in a mixed-mass rearrangement.

The [ordinary bulk-forest zero](two_loop_bulk_forests.md) is limited to
antifield-free ordinary subtractions in the leading direct-source
channel. Independent review confirms all eighteen cograph species cases
and the full open source-row identities, including a symbolic external
hatted momentum. The nonlinear source uses its separate mixed vector
identity. Proper source, contact, finite restoring and antifield
counterterms are explicitly outside this zero statement.

## Concurrent two-loop engine and the open-momentum forest

Upstream commit `c73b405ef38a0dd90b6e3d5e982b6d0fd74729f1`
contributed a general two-loop engine and two numerical momentum-point
outputs while Stage 28 was being calculated. Its files and original
guide are preserved. Its source was inspected; the complete numerical
two-loop driver was not independently rerun here.

The executable [denominator audit](chiral_forest_audit.md) imports the
actual upstream `E2.denom` function. A proper subgraph's external
momentum is an outer loop variable and has a hatted part. The upstream
denominator expansion retains only its barred part; this omits
\(2\hat k\cdot\hat q\) and \(\hat q^2\). The independently
calculated open gaugino self-energy has equal barred and hatted slash
pole coefficients. The incomplete denominator produces coefficients
1 and 2, respectively. A separate exact nested integral proves that such
an omission can change a finite two-loop contribution.

This is a specific denominator defect, not a claim that the engine
deletes every open evanescent tensor. Its global hatted-cycle mechanism
preserves cross-boundary contractions and passes the crossed-word check.
Nor does the audit prove that the final recorded on-shell coefficient
changes: the missing terms still have to be sewn through all of its
actual cographs.

The [replacement Taylor kernel](forest_taylor.md) generates the complete
denominator polynomial with open hatted momentum nodes and metric edges.
Its independent review checked 20 full derivative identities and all
30 degree-four hatted Gaussian tensors. It has not been integrated into
the full incoming two-loop driver, and is not presented as a completed
physical source forest.

## Reproduction and score

The recovery, chiral and completed two-loop certificate programs were
rerun in fresh Python interpreters; their recorded JSON outputs are
byte-identical. The full derivative lane was independently regenerated
in isolated temporary copies: all 14 raw channels and all 21 output
files agree byte for byte, including the density, word fixtures and
independent denominator-Taylor replay. The stage-level driver verifies
the same recorded outputs without relying on a previous process's
imports or caches.

There is no score increase assigned for a missing two-loop amplitude,
an all-order algorithm without its graph inputs, or an internal audit.
The repository remains at 76.5/100 under the original 28-item rubric.


## Complete exact cubic-source calculation and matching

The new [exact engine](two_loop_exact_engine.md) integrates the corrected
inner denominator into the original Wick/Clifford/colour machinery.
The exact integer polynomial backend uses full lexicographic key rows
and checks bounds before machine-integer products and reductions.
No overflowing fixed-radix key or floating coefficient reconstruction
is used. The ordinary one-loop gate regenerates all 76 contractions
and checks all original outputs against the independent simplex result.
The selected two-loop graph is separately compared with its analytic
source forest, including every pole and logarithm coefficient.

The [canonicalization review](two_loop_exact_canonical_review.md)
independently constructs every ordinary-action orbit, verifies the
Majorana signs in barred and hatted branches, proves the massless
self-edge and explicit external-hat-derivative zeros, and transports
all three free source colours. Its 17,189 checks include the complete
inner Taylor bound. During checkpoint reuse, 1,064 previously calculated
source-orbit members agreed as complete prepared tensors and 350
previously calculated proved-zero graphs were zero. A second complete
run uses no checkpoint input at all and reproduces the entire audit
byte for byte. Future checkpoints additionally hash all fourteen
scientific source files and reject missing or changed provenance.

The full sum contains six unreduced colour tensors. Their common finite
four-tensor vector is \(i(1/384,271/3456,0,1/24)\); the common prepared
pole vector is \(i(0,-7/288,0,0)/\epsilon\). The common coupling and loop
factor is \(g^3/(16\pi^2)^2\). All logarithms and zeta coefficients
cancel. The complete breaking family is zero. All sixteen original
entries at every external bidegree satisfy the independently classified
local basis, with 960 exact reconstruction checks.

The [source/partner proof](chiral_source_matching.md) was required after
this sum. It retains the nonzero coloured classical partner. A complete
ordinary field/antifield/spurion census shows that the relevant ordinary
source poles contain only barred highest-spin tensors; their continued
variation first introduces an open hatted word, with no epsilon-dependent
coefficient. Pole extraction therefore has no finite commutator on these
specific sectors, including the second-order double poles. The separate
97-check lowest-coupling source zero removes the mixed bulk/source
bracket. Complete bulk and action-breaking cographs are zero. The finite
source-forest subtraction is the required lower insertion, and its extra
open-hat choices have zero remaining physical graphs. This closes the
specified antifield-degree-zero cubic-source coefficient in the declared
source prescription. It is not the complete two-loop Noether charge.

## Nonlinear matter-source review

The [open-colour calculation](chiral_generalized.md) cuts the original
matter line before any cyclic trace simplification. All eight matrix
words remain distinct. The raw two-gaugino result contains the two
Majorana orders, whereas the ordinary ghost/gaugino result retains its
ordered ghost and gaugino labels. Their independently determined finite
source correction cancels the transposed word. The direct exact gate
has 772 checks; the independent full-Majorana, polynomial and bridge
calculation has 5,093, and both were independently replayed byte for byte.

The nonlinear source introduces a nonzero ordinary order-g bubble that
vanished in the linear-source case by semisimplicity. It has now been
calculated with both matter indices open. Its covariant divergence has
zero ghost-free supersymmetry variation before Laurent expansion, and
its ultraviolet coefficient has no finite internal-dimension tail.
The review also exhibits a nonzero homogeneous finite-source change.
Consequently the generalized formula explicitly fixes that finite
normalization instead of asserting scheme independence. The pure-gauge
breaking bridge is shown zero with an open original spinor endpoint;
no invalid trace-of-one-generator argument is used for the polynomial
Jacobian. The nonzero-superpotential example retains the contraction
into the potential itself, as well as its nonzero classical partner.
