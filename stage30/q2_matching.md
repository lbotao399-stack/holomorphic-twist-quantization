# Further original-source matching for the two remaining cubic inputs

The sources are the original completed
\(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\)
and \(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\), in the massless pure gauge-multiplet theory.
The requested outputs are respectively \(\Lambda^C_c,V^D_\nu\) and
\(\Lambda^C_c,\Lambda^D_d\), at coupling degree three. Their
mass-independent local momentum degrees are three and two.

Stage 29 calculated the raw and strict proper-pole-prepared local
zeros with the stated terminal fixed-hatted-state contractions.
They do not imply that the two hatted output spinor rows can remain
open in that zero statement. The new
[ordinary open source pole](q2_outer_source_pole.md) makes this
distinction concrete. The following additional calculations close five actual
matching inputs, including the ordinary two-loop classical-partner
field-output blocks. They **do not identify the complete two-loop
physical charge**: the joint ordinary source/partner pole and contact
normalization, and current matching remain explicit requirements.
General matter, masses, additional source words and higher coupling
degrees are separate.

## 1. Finite bulk insertions and direct completed-source brackets

The calculation retains arbitrary regular finite coefficients in the
original renormalizable split-rotation-covariant counterterm class,
including independent barred and hatted kinetic coefficients and their
positive powers of \(\epsilon\). Each propagator and counterterm keeps
its original Majorana orientation. No equation of motion is imposed.

The complete new one-loop remaining-graph census has 53 families. Its
nonempty breaking and ordinary-action cases are:

| Original insertion and remaining vertices | \(\mathfrak f\bar\lambda^2\) attachments | \(\bar\lambda^3\) attachments |
|---|---:|---:|
| Linear source defect, finite gaugino kinetic, original gaugino-vector vertex | 24 | absent source defect |
| Linear source defect, finite gaugino-vector vertex | 6 | absent source defect |
| Nonlinear source defect, finite gaugino kinetic | 6 | absent source defect |
| Original three-gaugino breaking and finite gaugino kinetic | 24 | 144 |
| Quadratic vector-gaugino breaking and gaugino-vector vertex | 8 | 24 |
| Quadratic vector-gaugino breaking and three-vector vertex | 12 | 0 |
| Cubic two-vector/gaugino breaking | 4 | 0 |
| Cubic three-gaugino breaking | 6 | 36 |
| Nonlinear field-strength source and quadratic vector-gaugino breaking | 4 | absent field strength |

The direct completed-field-strength kinetic bracket has six attachments;
its nonlinear interaction bracket has three source-only tadpoles. The
ordinary gauge-source bracket with the rigid gauge-fixing mixing has two
and six attachments in the respective channels. These latter graphs are
retained, rather than dismissed by a connectivity argument.

### The exact endpoint identities

Use the original full slash
\(\slashed k=\bar{\slashed k}+\hat{\slashed k}\), original
charge-conjugation matrix \(C_d\), and fixed commuting spinor \(s_0\).
The hatted endpoints obey

\[
s_0^T\widehat C\Gamma^m s_0=0,
\qquad
s_0^T\widehat C\Gamma^{[m}\Gamma^{n]}s_0=0.
\tag{1}
\]

These follow from transpose antisymmetry. A rank-three word is not zero
by this argument and is retained as a negative control in the program.

With a barred external vector index, the source-defect and direct
completed-source numerators are the original rows

\[
\left[
C_d\hat{\slashed k}\slashed k\gamma_\mu
\slashed q C_d^{-1}
\right]_{\lambda_-,\bar\lambda_{\dot a}},
\qquad
\left[
C_d\bar{\slashed k}\slashed k\gamma_\mu
\slashed q C_d^{-1}
\right]_{\lambda_-,\bar\lambda_{\dot a}}.
\tag{2}
\]

Here \(q\) has the same hatted loop vector as \(k\), up to its
actual routing sign; their barred parts are kept independently
symbolic. Every even-hatted part of (2) has the wrong barred chirality
between its two displayed source rows and vanishes identically. Odd
parts have zero hatted integral at barred external momenta. The
nonlinear defect leaves its original hatted vector external, so cannot
give the specified barred-vector output.

No longer Clifford word is hidden by a finite kinetic insertion:

\[
\begin{aligned}
\slashed k\bar{\slashed k}\slashed k
&=(\hat k^2-\bar k^2)\bar{\slashed k}
 -2\bar k^2\hat{\slashed k},\\
\slashed k\hat{\slashed k}\slashed k
&=(\bar k^2-\hat k^2)\hat{\slashed k}
 -2\hat k^2\bar{\slashed k},\\
\slashed k\hat{\slashed k}\gamma_5\slashed k
&=-(\bar k^2+\hat k^2)\hat{\slashed k}\gamma_5.
\end{aligned}
\tag{3}
\]

The independent vector and axial finite cubic tensors are checked
separately. The source-only tadpoles are the original massless
polynomial integrals, before any auxiliary-mass rearrangement.

### The action-breaking counterterm is checked separately

For one vector index and two momentum powers, the complete quadratic
breaking basis consists of

\[
\gamma_M\bar k^2,\quad\gamma_M\hat k^2,\quad
k_M\bar{\slashed k},\quad k_M\hat{\slashed k},\quad
\gamma_M\bar{\slashed k}\hat{\slashed k}.
\tag{4}
\]

Barred and hatted blocks have independent coefficients. The auxiliary
mass tensor \(\gamma_M m^2\), when needed for rearrangement, is also
checked. Chirality makes axial partners redundant on the original
rigid-spinor row. The graph topologies either contain
\(\Xi^TC_d\,(4)\,\slashed q C_d^{-1}\) ending at an original
dotted source row, or one extra original barred vector vertex and
fermion propagator. The first row is identically zero by chirality and
(1); the second has zero even-hatted part and an odd-hatted remainder.
The degree-three hatted word that can appear in (4) contains the same
hatted loop vector twice and reduces to rank one before (1) is used.

For the cubic two-vector/gaugino breaking, the eight original barred
tensors

\[
\begin{gathered}
\gamma_\mu k_\nu,\ \gamma_\mu p_\nu,\
\gamma_\nu k_\mu,\ \gamma_\nu p_\mu,\
\delta_{\mu\nu}\slashed k,\ \delta_{\mu\nu}\slashed p,\\
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}k^\rho,
\qquad
\gamma_{[\mu}\gamma_\nu\gamma_{\rho]}p^\rho
\end{gathered}
\tag{5}
\]

and their hatted-derivative partners are attached to the actual single
field-strength vector and actual dotted source. Each even-hatted
numerator vanishes before integration; the odd remainder has zero
hatted integral. Thus the earlier two-field-strength identity is not
being transferred to this different source.

Every placement of the cubic three-Majorana breaking has either an
internal \(\Xi^TC_d\gamma_M\slashed k C_d^{-1}\) dotted-source
endpoint, or the ordinary two-dotted-source bubble. The first is zero
by (1) and chirality. The second is the complete bubble in Section 3.
Equation (3) covers its finite kinetic insertions as well.

Direct finite transformations of an original barred gaugino retain all
barred, mixed and hatted curvature components and the auxiliary field.
The barred curvature and auxiliary term have the wrong chirality; mixed
and hatted curvature terms give precisely (1). Their complete tensors
vanish before a remaining graph is formed.

Finally, the nonzero ordinary gauge-source/mixing topologies have the
exact adjacent cancellation
\(\slashed k^2=-k^2\). The remaining original dotted source meets
\(\Xi\), whose dotted entries vanish. The original pole coefficient
is not needed for any of these zeros: they hold for arbitrary scalar
Laurent coefficients throughout the displayed counterterm class.

The result is therefore

\[
\boxed{\text{finite ordinary bulk remainders}=0,
\qquad\text{direct completed-source remainders}=0,
\qquad\text{action-breaking counterterm remainders}=0}
\tag{6}
\]

in both stated channels. The 460 checks in
[q2_bulk_matching.py](q2_bulk_matching.py) include symbolic commuting
hatted endpoints, independent original barred momenta, every original
spinor/vector entry, and both one- and three-hatted-direction Clifford
realizations. The formal proof is (1)–(5), not a continuation inferred
from those matrix dimensions.

## 2. Previously missing rigid-degree-one ordinary source poles

The complete ordinary one-loop \(g^2\) source
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\), into
two original field/antifield outputs and with one rigid ghost, has 22
original one-particle-irreducible attachments:

| Outputs | Attachments |
|---|---:|
| \(\Lambda,\bar c\) | 4 |
| \(V^\ddagger,\Lambda\) | 4 |
| \(\Lambda^\ddagger,V\) | 10 |
| \(D^\ddagger,\Lambda\) | 4 |

Fourteen have the exact rigid-mixing cancellation ending directly at
a dotted source. Four have that cancellation followed by one original
gaugino-vector vertex. Four come from the original auxiliary
supersymmetry-antifield vertex. In each of the last eight attachments,
the complete remaining row is

\[
\left[\Xi^TC_d\gamma_M\slashed k C_d^{-1}
\right]_{\bar\lambda_{\dot a}}=0.
\tag{7}
\]

For barred \(M\), its barred-slash term has the wrong chirality and
its hatted-slash term contains the first zero in (1). For hatted
\(M\), the roles interchange. This holds with arbitrary barred and
hatted momentum, before integration. Every output antifield index
remains open; the zero is on the original source endpoint.

All free antifield vertices have one propagating endpoint and hence a
bridge. The selected-rigid-ghost theory has no interacting
\(B^\ddagger\) vertex. These exclusions are checked alongside the
complete original cubic/quartic and gauge-fixing vertex census.

Thus **all these ordinary rigid-degree-one amplitudes, their poles,
and their finite parts are zero**. This fills the rigid-degree-one block
left open by Stage 29's ordinary two-gaugino source pole. The independent
certificate [q2_pair_rigid_poles.py](q2_pair_rigid_poles.py) has 109 checks.

## 3. The order-g ordinary barred-gaugino pair gate with every derivative

Give the two source gauginos arbitrary finite ordered words of
\(D_{+\dot a}\), with no reordering of those words. The complete
original vector bubble numerator is

\[
\slashed k\gamma_M(\slashed k-\slashed p)C_d^{-1}.
\tag{8}
\]

For barred \(M\), its original two-dotted-source tensor is zero
pointwise: zero or two hatted slashes leave an odd barred Clifford
word, and a single hatted slash gives (1). For hatted \(M\), only
the three-hatted-word possibility needs integration.

At a fixed Feynman parameter \(x\), shift
\(\hat k=\hat\ell+x\hat p\). The hatted Gaussian is independent
of all barred loop coordinates. Its exact Clifford average is

\[
\begin{aligned}
&\left\langle
(\widehat{\slashed\ell}+x\widehat{\slashed p})\,
\Gamma_M\,
(\widehat{\slashed\ell}-(1-x)\widehat{\slashed p})
\right\rangle_{\hat\ell}\\
&=\frac{\langle\hat\ell^2\rangle}{d-4}(d-6)\Gamma_M
-x(1-x)\left(\hat p^2\Gamma_M
 -2\hat p_M\widehat{\slashed p}\right).
\end{aligned}
\tag{9}
\]

The ratio in (9) is the Gaussian covariance per hatted direction;
it is regular in the Schwinger-parameter representation. No division
by a state invariant is made. Every term is a rank-one word, so the
complete source tensor is zero by (1).

Every source holomorphic derivative multiplies (8) only by barred
loop/external momenta. Thus it can be left entirely unevaluated while
the hatted Gaussian in (9) is taken. This proves the zero for **every
ordered word**, including arbitrary external hatted momentum; it is
not an extrapolation from a finite derivative sample.

At order \(g\), the covariant-derivative connections supply only
source-only single-fermion contractions. Their complete
\(\slashed kC_d^{-1}\) dotted-source tensor is already zero,
before multiplication by any derivative polynomial. The original
gauge-antifield/mixing graph has the same exact zero endpoint after
\(\slashed k^2=-k^2\), independently of the derivative placements.

Consequently the differentiated ordinary pair insertion and its gauge
antifield companion vanish as entire meromorphic amplitudes. The 33
checks in [q2_derivative_pair_gate.py](q2_derivative_pair_gate.py) leave
all barred loop coordinates unintegrated and retain a nonzero original
rank-three numerator before the hatted Gaussian average.

This supplies the ordinary derivative-pair gate required when a
known one-loop source coefficient is reinserted. The independent
ordinary two-loop classical-partner calculation is in Section 5.

## 4. Finite internal-dimension source tails

Strict pole subtraction of the original open inner Clifford tensor was
the Stage 29 prescription. Its difference from the older source guard
also contains the finite inner coefficient produced by a closed
**internal** hatted metric factor. This extra coefficient has now been
calculated independently of the strict poles.

The inner segment is expanded into all antisymmetric ranks while its
spinor indices remain open. Only metric cycles already closed at this
stage count as internal dimension factors. The outer words are sewn
afterwards. In particular, a dimension factor created by that later
sewing is not moved into the inner subtraction.

All four source dotted assignments for \(\mathfrak f\bar\lambda^2\)
and all eight for \(\bar\lambda^3\) were regenerated with all eight
barred external momentum coordinates symbolic:

| Source | Original graphs per assignment | Individually nonzero finite moment tensors | Distinct summed moment slots | Nonzero final slots |
|---|---:|---:|---:|---:|
| \(\mathfrak f\bar\lambda^2\), all four assignments | 51 | 256 | 64 | 0 |
| \(\bar\lambda^3\), all eight assignments | 216 | 768 | 192 | 0 |
| Total |  | **1,024** | **256** | **0** |

Each slot retains the original family, proper-subgraph placement,
unreduced colour tensor, complete output tensor, outer scalar integral,
outer dimension power, and both complementary auxiliary-mass powers.
The cancellation therefore holds **before the outer scalar integral**,
separately in each such slot. No continuation is assigned to the
rank-three state invariant.

The scalar and rank-four complements remain zero by the Stage 29
original-numerator chirality identities, which hold before the inner
expansion and before this linear finite-coefficient operation. The
existing original-path boundary audit is rerun before every calculation.

[q2_finite_forests.py](q2_finite_forests.py) generates all twelve
compressed complete original graph ledgers. The separate
[q2_finite_forests_checks.py](q2_finite_forests_checks.py) performs
1,365 checks, including an independent exact reaggregation of every
complete tensor and equality of every original graph-key set with the
corresponding strict-pole calculation.

## 5. The original coloured classical partner

The completed source is essential here. In the original normalization,
\(\mathfrak f\) is the barred field-strength polynomial plus
\(\lambda_-^\ddagger\) with coefficient \(+1\). Its field variation
contains

\[
-[C_d\bar\gamma^\mu\partial_\mu\Lambda]_{\lambda_-}
-g[C_d\bar\gamma^\mu[V_\mu,\Lambda]]_{\lambda_-}.
\tag{10}
\]

Both nonzero polynomials cancel the opposite terms in the original
antifield antibracket. No field equation is imposed. The hatted
remainder is the original \(E_{\mathfrak f}\) breaking insertion.
Consequently the ordinary four-dimensional classical partner is the
full gauge rotation of each source colour, with its original ghost,
completed antifield terms and graded signs.

The actual ordinary field-output graphs contain that ghost and the
original quadratic rigid gauge-fixing mixing. Their complete
two-loop \(g^3\) census has 436 attachments: 226 for the linear
field-strength source, 42 for its nonlinear part and 168 for the
three-gaugino source. All 1,140 proper one-loop cycles are recorded.

In each graph the full mixing slash cancels its adjacent full
fermion propagator by \(\slashed k^2=-k^2\). Its remaining fermion
path has at most two gaugino-vector vertices. Direct dotted endpoints
vanish; one-vertex endpoints obey (7). Two-vertex endpoints either
have both vector indices barred, giving a chirality/rank-one zero,
or have those indices paired. The latter's possible three-hatted
words have an actual repeated index and reduce to rank one, for
example

\[
\sum_m\Gamma^m\Gamma^r\Gamma_m=(d-6)\Gamma^r.
\tag{11}
\]

If the rigid path ends externally, the remaining source-source
fermion path is a direct zero propagator or a barred-vector
two-gaugino tensor zero. The alternative hatted-vector branch has a
zero rigid-to-external rank-one endpoint. Thus every original
partner graph vanishes before integration.

Every proper cycle contains both incident mixing edges or neither;
the exact inverse-propagator cancellation stays on one side of its
pole extraction. Explicit expansion and sewing of every possible
inner segment in (11) preserves a rank-one term separately.
The source-containing cycles are included. Twenty additional
one-loop quadratic bulk and split-mixing counterterm remainders also
have zero complete endpoint tensors for arbitrary scalar Laurent
coefficients.

The result in the declared minimal source/partner prescription is

\[
\boxed{
\left.R^{(2)}s_0
(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e})
\right|_{g^3;\,\Lambda^C_c,V^D_\nu}=0,
\qquad
\left.R^{(2)}s_0
(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
 \bar\lambda^E_{\dot e})
\right|_{g^3;\,\Lambda^C_c,\Lambda^D_d}=0.
}
\tag{12}
\]

The complete source definition, colour rotations, original numerator
proof and proper-boundary calculation are in
[q2_coloured_partner.md](q2_coloured_partner.md).
[q2_coloured_partner.py](q2_coloured_partner.py) contains 4,215 exact
checks and all original graph records. This computes the ordinary
partner block itself; it is not inferred from a breaking-amplitude
zero.

## 6. A nonzero ordinary finite source subgraph

The ordinary order-\(g^2\) source
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\to\widehat V_M^C(p),\widehat V_N^D(q)\)
has zero ultraviolet pole but a nonzero finite amplitude.
Its complete original Majorana and colour coefficient and exact
all-\(\epsilon\) parameter kernel are now calculated in
[q2_pair_triangle_finite.md](q2_pair_triangle_finite.md).

This is relevant to the remaining matching, not merely to an
unrelated external-momentum check. With \(\hat p=0\), the full
kernel remains nonzero. In particular, at
\(p^2=q^2>0\), \(p\!\cdot q=0\), its exact finite coefficient is

\[
\frac{ig^2}{32\pi^2}\epsilon_{\dot a\dot b}
\sum_x(F_{ACx}F_{BDx}+F_{ADx}F_{BCx})
(s_0^T\widehat C\Gamma^{[MNr]}s_0)\hat q_r.
\tag{13}
\]

Its next sewing can contain the complete open tensor

\[
\sum_{m,n,r}
(s_0^T\widehat C\Gamma^{[mnr]}s_0)
(s_0^T\widehat C\Gamma_{[nr]})_u
(s_0^T\widehat C\Gamma_m)_v,
\tag{14}
\]

which is nonzero with the original hatted output spinor indices
\(u,v\) open. Closing those outputs with the fixed source spinor
would erase it and is not an open-counterterm proof.
The original complete kernel retains every positive power of
\(\epsilon\); those terms must remain through the next proper
subtractions and the outer integral.

## 7. What remains in the two-loop identity

The complete source Ward identity still retains

\[
R^{(1)}s_1\mathcal O,
\qquad s_2\mathcal O,
\qquad
(S_d,\delta\mathcal O^{(2)})-\delta P^{(2)},
\tag{15}
\]

along with the mixed bulk/source counterterms in the ordinary source
identity. The ordinary partner block has now been computed in (12).
Its zero does not evaluate the variation of the ordinary two-loop
source pole or the difference between that variation and the
partner subtraction. Likewise, the new ordinary derivative-pair gate
only applies when the lower source insertion has actually been
reduced to its stated pair and spectator terms, with all open
evanescent continuations and contact counterterms accounted for.

Equations (6), (7), (9), (12), and the complete finite-source-tail
sums are new calculated inputs to this matching. They do not remove
the remaining requirements in (15), do not choose a physical current
normalization, and do not establish \(Q_2=0\).

The subsequent [open-source calculation](q2_outer_source_pole.md),
[partner and counterterm variation](q2_open_partner_recovery.md),
[lower-antifield contacts](q2_open_antifield_contacts.md), and
[direct action-breaking calculation](q2_open_breaking_tensor.md)
now evaluate the rank-three/open-rank-two/open-rank-one
mixed-momentum pole with both final hatted indices free. The direct
\(+i/(48\epsilon)\) and counterterm \(-i/(48\epsilon)\)
coefficients cancel, multiplying the same complete colour tensor.
The vector-propagator sign in the earlier ordinary-source packet
is corrected explicitly in
[the correction record](q2_vector_propagator_correction.md).
These new open results do not rely on the final constant-state
contractions of the older ledgers. Their physical finite recovery
remains uncomputed: the exact massive Taylor finite coefficient
retains an auxiliary infrared-mass logarithm.

The subsequent [complete quadratic and massless finite packet](q2_open_physical_finite.md)
evaluates the ordinary source at nonexceptional barred symmetric
momenta and cancels the full original quadratic breaking pole, including
its \(p^2\) double and simple poles. An independent
[finite integration](q3_q2_p2_finite.md) reproduces its exact
dilogarithm and logarithmic coefficients. The final hatted output
indices remain open. The specified external kinematics do not give
the full continued kernel needed for further divergent insertion;
the other Ward terms and the joint current normalization remain.

The [direct massless breaking](q2_open_massless_breaking.md)
now separately evaluates the original 102 graphs and all 306 proper
cycles per dotted assignment. Its bare-graph difference from the
ordinary-source variation is an explicit vanishing parameter
divergence. Its proper-forest equality follows from the actual
open inner residues and exact outer bubbles. Their finite Ward
difference is zero in the specified open tensor. The
[general barred extension](q2_general_barred_ward.md) proves that
same equality at every epsilon for all nonexceptional barred
Euclidean momentum pairs, including collinear pairs. Other open
tensors, external hatted momenta and the other terms in (15) remain.

```bash
python stage30/q2_bulk_matching.py --check
python stage30/q2_pair_rigid_poles.py --check
python stage30/q2_derivative_pair_gate.py --check
python stage30/q2_finite_forests_checks.py --check
python stage30/q2_coloured_partner.py --check
python stage30/q2_pair_triangle_finite.py --check
```
