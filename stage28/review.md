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

## Complete mixed two-loop coefficient and source matching

The [mixed result](two_loop_mixed_result.md) sums all 19,536 original
Wick contractions for the zero-added-derivative
\(f^A f^B\bar\lambda^E_{\dot a}\) source at \(g^3\).
Both input dotted components and all thirty-two original output
spinor entries are retained. Its six finite colour rows have eight
barred momentum coefficients each; the ten simple-pole rows, separate
evanescent-source family and nonzero action-breaking family are
recorded independently. All logarithms, zeta coefficients and higher
poles cancel. The ordered two-fermion kernel has a factor \(1/2\)
when converted to the local density.

The [independent Lorentz review](two_loop_mixed_basis_review.md)
caught two missing spin-\(5/2\) covariants. The corrected full space
has twenty dimensions. One generic momentum pair has rank eighteen
and is insufficient to reconstruct a general element of that space.
The code supports a second fixture for unrestricted recovery. For
this particular graph family a separate all-momentum chirality proof
sets all twelve undotted coefficients to zero, after which the eight
barred coefficients are determined by one unrestricted fixture.
The conditional recovery interface explicitly requires that theorem;
zero fixture entries alone do not authorize it.

The [hatted-chain certificate](two_loop_mixed_hat_certificate.md)
also closes a genuine algebraic issue. The scalar normalization of
the original commuting hatted spinor does not imply that its rank-three
bilinear is zero. The complete leading graph census permits only
eight pairs of candidate rank-three chains per source component.
Every one contains adjacent equal hatted momenta whose Clifford square
reduces exactly to the scalar momentum square, eliminating the
rank-three coefficient before integration. This is a full branch
proof, including the open words crossing source-forest boundaries.
It is not a general normalized-trace replacement for each chain.

The complete raw sum was regenerated in a fresh calculation with
no amplitude checkpoint input. All 872 prepared graph tensors and
all available separate bare/forest records agree with the reference.
The decompressed 7,291,997-byte audit is byte-identical. The second
evaluation changes only the tensor attachment order, after reproducing
the entire 14,376-check one-loop certificate byte for byte. The
[independent coefficient calculation](two_loop_mixed_reconstruction_review.md)
uses its own fraction arithmetic, colour transport and full-entry
linear solver. It reaggregates all individual graphs from the checked-in
compressed record, compares all 340 nonzero raw scalar entries,
checks 5,632 full-entry equations, 880 primary coefficient equalities,
880 input exchanges and 880 fermion exchanges. All thirty-two entries
of a concrete Lie-algebra evaluation are independently checked; its
\(5/24\) entry proves that the answer survives actual Lie identities.
All 224 rational cells in the final four tables were also checked
against that independent extraction.

The [source matching proof](chiral_mixed_source_matching.md) has
479 checks. Unlike the three-field-strength case, the ordinary
order-\(g\) source bubble is nonzero and genuine evanescent
ordinary-source families are allowed. The proof calculates the
complete open pole, retains the coloured classical partner, and
enumerates the field, antifield and rigid-ghost source families.
Independent review found an additional one-field two-loop antifield
sector; its seven families are now included and their rank-one
constant-state coefficient is exactly zero. Source-subgraph boundary
momenta remain open until the continued variation is sewn to the
remaining graph.

The [2,011-check bulk calculation](two_loop_mixed_bulk_counterterms.md)
does not discard the nonzero direct finite-counterterm topology.
Its coefficient multiplies the ordinary source bubble, while the
mixed action/source bracket supplies the negative whole source pole.
Their sum is finite before the positive-epsilon bulk coefficients
are evaluated. Consequently the potentially finite epsilon-times-pole
terms cancel. Singular bulk terms remain in the complete source
identity. This is the required cancellation in the declared finite
normalization, rather than an assumption that every finite cograph
vanishes separately.

These results close the specified mixed field coefficient of the
restored source differential. They do not determine other input
words, arbitrary two-loop derivatives, higher couplings, antifield
outputs or the joint physical-current normalization.

## Multiple hatted chains at arbitrary orders

[chiral_hat_state.md](chiral_hat_state.md) proves the full quartic
Clifford identity in eight hatted dimensions, checking all 3,876
quartic monomials. Equally normalized commuting states give contracted
ordered rank-three bilinears of 42 and 0. This is an exact
counterexample to deducing a separate normalized trace rule from
scalar normalization. It does not assign a dimensional continuation.

The [two-chain implementation](recovery_two_chains.md) retains every
surviving antisymmetric rank. Its 2,078 checks compare complete matrix
contractions in three independent states and include explicit
Laurent negative controls. Review caught a missing-data guard hole:
one supplied state continuation could introduce another unresolved
state tensor. The corrected code checks after substitution as well
as before it, including simultaneous dependent substitutions. The
[independent review](chiral_two_chains_review.md) records the fix and
the fresh byte-identical replay.

The [regular-module attempt](chiral_regular_module.md) was separately
checked in 1,757 exact cases. Its scalar-state evaluation equals the
normalized regular trace on every left Clifford multiplication
operator. The original rank-one source tensor has open pairing one
but normalized trace \(2^{-n}\), where this integer \(n\) counts
hatted directions. The exterior-basis resolution forces this ratio
for every cyclic extension containing the source tensor. Furthermore,
one and two insertions of a rescaled source have normalized traces
\(a/2^n\) and \(a^2/2^n\); both can equal one only for \(n=0\).
Thus the bare-word construction does not supply a consistent full
source/contact normalization. The construction remains unadopted,
and other formal completions are not ruled out.

The all-loop Ward recursion remains a conditional exact recovery
procedure with explicit graph, evanescent-state and source-normalization
inputs. No numerical all-loop answer is inferred from the new algebra,
and no additional rubric points are assigned for this partial coverage.

## Terminal algebra for arbitrary chain count

The [general terminal reducer](chiral_many_chains.md) removes the
restriction to two state bilinears. The proof follows every original
dummy index through complete Clifford expansion: total incidence two
forces each joined metric component to be a closed cycle or a path
with two blade endpoints. Its graph representation retains the full
ordered tensor contraction. Canonical relabelling includes every local
blade sign; exchanging parallel edges changes two signs and has net
sign one. Opposite signs from a graph automorphism prove an exact zero.
Disconnected graphs factor, while genuinely connected graphs remain
separate tensors. No algebraic independence or dimension-specific
Fierz quotient is asserted.

The 8,394-check final packet includes 1,992 complete word/cut patterns
in three full matrix states, every local orientation of two genuinely
connected examples, and five connected examples in four states.
The ordered two-chain convention is separately checked through rank
sixteen. All raw matrix contractions use a checked integer bound.
Independent review and a fresh byte replay passed. In the explicit
eight-dimensional matrix example, the tetrahedral four-chain value
is \(-126\), whereas two disconnected rank-three pairs give
\(42^2=1764\). Neither value is assigned to a dimensionally continued
physical state.

The Laurent guard checks after simultaneous substitution, rejects
undefined functions even at numeric arguments, and requires each
coefficient to be an exact finite number. Floating-point constants,
unspecified coefficients, unknown state tensors and unspecified-order
remainders fail explicitly. This closes the identified missing-data
holes without imposing a state continuation.

## Remaining cubic sources and a new ordinary source gate

The [55,660-check original-graph assessment](two_loop_remaining_obstruction.md)
enumerates the leading remaining \(f\bar\lambda^2\) and
\(\bar\lambda^3\) families. A complete original
\(\Delta_{\rm bar}\) plus two hatted gaugino-vector numerator
contains two rank-three chains with independent loop momenta.
Their exterior coefficients are opposite. The full hatted Gaussian
has a nonzero covariance determinant multiplying the contracted
rank-three state tensor. All source/output spinor entries, the
arbitrary-vector-momentum coefficients, the exact topology and the
separate Wick, source and hatted-orientation signs are retained.
The certificate was independently replayed. No complete integrated
sum or nonzero restored coefficient is inferred from one numerator.

The [ordinary pair-source gate](two_loop_barlambda_pair_source.md)
was then calculated with full external hatted momentum. The
Gaussian-averaged three-gamma numerator reduces to one-gamma terms;
the original dotted endpoint blocks and rank-one state identity
make the entire meromorphic order-\(g\) one-vector bubble zero.
The other original one-particle-irreducible source family is the
gauge-antifield vertex with rigid mixing. Its full slash-square
cancellation leaves an exact zero dotted source endpoint. The
coloured gauge-partner ghost/vector insertion is enumerated and
is the same zero bubble, with its source ghost external.

At order \(g^2\) with external gauge ghost and vector, the possible
nonlinear gauge variation of the order-\(g\) one-vector pole is
therefore zero. The bulk gauge-antifield terms retain two fermions
or start at higher coupling; the free vector-antifield term does
not act on this source. Every relevant alternative in the complete
rigid-zero local source census has a vanishing rank-one state factor.
The maintained full coloured ordinary gauge identity then makes
the possible rank-three two-vector pole transverse in both
independent momenta. Its two one-derivative momentum coefficients
must both vanish. The 165-check calculation and this source-Ward
argument were independently reviewed and replayed.

This excludes that specific bosonic source pole. The two-fermion and
rigid-degree-one order-\(g^2\) source poles, their finite
continuations and the complete remaining two-loop sums remain open.
The completed one-loop arbitrary-derivative result is unaffected:
its relevant original families have at most five hatted letters,
or four with one connection, and cannot contain two rank-three chains.
