# BMHV bulk Ward completion for the contracted two-b insertion

Scope: pure four-dimensional \(\mathcal N=1\) SYM, physical exterior
fields and antifields, one loop, ordinary shifted Feynman gauge,
and the pinned chiral ghost ray \(\xi=t\xi_0\),
\(\xi_0=(-1,0,0,0)^T\). The translation ghost and its antifield
are set to zero on this ray. This is a check of the integrated bulk
defect needed at the bridges, not a claim for general supersymmetry
ghosts, matter, an arbitrary source, or exterior evanescent states.
The [pinned action and defect](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex)
determine the vertices; no twisted amplitude is an input.

## Finite bulk census

The coefficient of \(t^n\) in the integrated defect has canonical
dimension \(4+n/2\), ordinary ghost number \(1-n\), and left
Cartan weight \(-n/2\), with weights normalized so a Weyl doublet
has weights \(\pm1/2\). Use the four-dimensional labels after the
physical projection, and keep derivatives as separate weight
slots (this overcounts by not imposing dotted contractions,
fermion antisymmetry, or integration by parts).
In the gauge-fixed theory with the multiplier eliminated,
\(c'\) and \(D^\ddagger\) each carry dimension 2 and ghost
number minus one; \(V^\ddagger\) carries dimension 3 and
\(\lambda^\ddagger\) dimension \(5/2\). The ghost antifield
has dimension 4 and ghost number minus two; the antighost antifield
has dimension 2 and ghost number zero. The gauge ghost has
dimension zero but its multiplicity is fixed by the other
ghost numbers. The [exact census](replay-bmhv-bb-bulk-census.py)
verifies 22 possible types at degree one, 7 at degree two and
none at three or four, by two enumerations (maximal weights
and a direct weight generating function). For \(n\ge5\), even
the minimal dimension \(2(n-1)\) of the required negative
ghost number exceeds \(4+n/2\). Degree zero vanishes at the
level of the regulated master bracket in the real adjoint theory.

At degree one the only marked vertex is the cubic three-gaugino
defect. A primitive one-loop cycle uses exactly two of its slots,
so the exterior contains a gaugino. This excludes the seven
grade-allowed packets with a gaugino antifield and no gaugino.
The antighost-antifield vertex \(-c'^{\ddagger}\partial\cdot V\)
has one dynamical leg, and the square of that antifield none.
Neither is on a primitive cycle. The ordinary
\(D^\ddagger[c,D]\) vertex cannot put a \(D\) on a cycle:
at this rigid degree the ordinary cubic defect has already
used the one rigid ghost, so no rigid auxiliary termination is
available. Free auxiliary fields have no interactions.

The three apparent ghost packets left at degree one have
exteriors \(c'c\lambda\) (with a derivative),
\(c'cV\lambda\), or \(V^\ddagger c\lambda\).
Without a rigid mixing, a ghost segment and the gaugino segment
must be connected through a vector at each end. This requires
two ghost-vector and two gaugino-vector cubic vertices *in
addition to* the cubic mark. For the vector-antifield packet,
the end \(V^\ddagger[c,V]\) supplies one of the ghost-vector
vertices, with both dynamical slots internal; if its ghost were
exterior it would be a terminal insertion instead.
Any such one-loop cycle has at least five exterior slots:
for a cycle every vertex contributes its full valence minus
two, counting nondynamical exterior slots. The candidate
packets have at most four. Thus there is no surviving primitive
degree-one ghost or antifield term. The single exterior gaugino
would be a scaleless massless self-contraction (also zero by
the adjoint color contraction).

The remaining bulk field packets are the
[vector–gaugino bubble](bmhv-bb-g2-restored-vector-bridge.md),
[two-vector triangle](bmhv-bb-g3-restored-vector-bridge.md),
[three-vector box](bmhv-bb-g4-restored-vector-bridge.md),
and the three-gaugino zero in the triangle replay. The three
vector orders in the coupling, \(g^2,g^3,g^4\), assemble into
the rigid variation of the same Yang–Mills functional. In the
signed Stage 25 convention, the marked bulk coefficient is
\(+2g^2C_{\rm adj}/[3(4\pi)^2]\) times the variation of
\(\int F^A_{\mu\nu} F^{A\mu\nu}/4\), with the restoring
bracket opposite. Coefficients of an isolated cut should not
be compared across action-weight signs.

At degree two, the derivative and connection packets of the
gaugino antifield are the
[nonzero plus row](bmhv-bb-xi2-plus-antifield-restoration.md)
and the [vanishing other rows](bmhv-bb-xi2-minus-antifield-selection.md).
In the plus row the connection coefficient is
\(1/2+3/4-1/4=1\), equal to the kinetic coefficient; dropping
the shifted antighost–gaugino mixing would give \(5/4\).
The bracket of the quadratic plus-antifield restoring
functional is its negative (including the auxiliary companion
cancellation). The two-left-gaugino packets with
[auxiliary antifield](bmhv-bb-xi2-auxiliary-antifield.md) and
[antighost](bmhv-bb-antighost.md) vanish directly.
The only remaining grade-allowed packet, a gauge ghost with two
identical left gaugino antifields, has zero color contraction:
after resolving quartic tensors into products of structure
constants, a connected adjoint color graph with one cycle and
three exterior colors reduces to a triple adjoint trace or a
two-generator trace with a commutator. Both are alternating in
the two antifield colors; the equal-spin antifields commute.
There is no derivative to distinguish these slots.

## Consequence for the fixed local two-b row

The above is a completeness check for the **bulk** part of the
bridge subtraction. With physical exterior jets a tree sewn to
the bulk loop projects its joining edge to physical momentum
and polarization: work inward from the physical leaves; an
ordinary vector tensor cannot create one unpaired hat vector,
and a fermion chain with all vector indices and momenta barred
preserves the external hat-spinor projection. The same holds
for the chiral ghost and the shifted linear mixing. A bulk
restoring amplitude therefore cancels its marked primitive
loop before insertion of the common physical bridge; the source
transfer need not be specialized. A mark off the cycle instead
obeys the [separate remote-mark zero](bmhv-bb-outgoing-partner.md).
These are different statements from discarding all reducible
graphs by definition.

The [local representative](bmhv-bb-full-renormalized.md)
combines the actual source cuts, not just their field projection.
The [direct quartic source pole](bmhv-bb-quartic-source-pole.md)
and [direct antifield poles](bmhv-bb-antifield-incoming-poles.md)
supply the pole entries that were only inferred in the first
version of that note; the [uniform subtraction check](bmhv-bb-source-pole-mismatch.md)
checks cancellation of the source and bulk pole brackets.
The [unmarked outgoing check](bmhv-bb-outgoing-partner.md)
pairs the curvature variation and projected Majorana Euler
variation before integration. With zero extra finite source
change, it leaves no independent outgoing contribution to this
row. The direct bracket of the finite bulk restorers with
two-b is zero by polarization. The
[residual source packets](bmhv-bb-residual-local-packets.md)
and the separate auxiliary and antighost checks complete the
physical local source census. Accordingly the displayed
contracted \(s_1(bb)\) is closed in this specific prescription.
The highest-coupling *field component* has coefficient 3; the
chosen closed cohomology representative has coefficient 4.
Their difference is a component of an off-shell
\(s_0\)-variation, not an exactness statement for that
isolated tensor. General-kinematics open color, holomorphic
derivative source matching, and other operators remain separate.
