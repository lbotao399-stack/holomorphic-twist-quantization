# Stage 28: exact derivative sources, complex matter, and two-loop BMHV recovery

This stage calculates directly from the original dimensionally continued
action. It keeps the original spinor, colour and momentum tensors in the
declared output channels. The complete physical two-loop charge is still
open; neither a scalar master integral nor a formal scheme transformation
is substituted for it.

## Results against the requested problems

| Problem | Exact result in this stage | Remaining calculation |
| --- | --- | --- |
| Pure \(\mathcal N=1\) SYM \(Q_1\), arbitrary ordered \(D_{+\dot a}\) | All two-letter field-output amplitudes through coupling degree two; exact generating density for every finite ordered derivative word; original equation-of-motion terms retained | Higher coupling degrees in the fixed standard-gauge representative, general antifield outputs and higher rigid-ghost coefficients |
| Pure \(\mathcal N=1\) SYM \(Q_2\) | Complete exact leading \(g^3\), zero-derivative \(\mathfrak f^3\to\bar\lambda V\) and \(\mathfrak f\mathfrak f\bar\lambda\to\bar\lambda\bar\lambda\) coefficients: 26,544 and 19,536 original contractions, full open forests, independently proved source/partner matching and fresh byte-identical replays | Other inputs, derivative words, higher coupling degrees, full antifield outputs and joint Noether-current identification |
| General chiral matter \(Q_1\) | Gauge-restored leading two-gaugino coefficient for every covariant polynomial completed chiral source; both representation indices remain open, with nonzero invariant cubic \(W,\bar W\) allowed | Other matter-pair outputs, derivatives and the nonlinear higher-coupling source restoration |
| Recovery at every loop order | Noncircular local Ward recursion, full quadratic Batalin–Vilkovisky counterterm breaking, exact open Clifford algebra and terminal contraction of any finite number of chains preserving every connected state tensor | The original graph/source-counterterm coefficients and a consistent continuation of the surviving multi-chain state tensors with source/contact normalization |

The score remains **76.5/100**. The new evidence strengthens the existing
partial second-regulator items; it does not complete the missing channels
in E2–E4. The original rubric weights and write-up grades are unchanged.

## 1. Arbitrary ordered derivatives in pure SYM

The [derivation](derivative_theorem.md) and
[complete density](derivative_density.json) give the exact order-\(g^2\)
outputs

\[
\mathfrak f\mathfrak f\longrightarrow\bar\lambda V,
\qquad
\mathfrak f\bar\lambda_{\dot a}
\longrightarrow\bar\lambda\bar\lambda,
\]

and the zero arrays in the other two-field channels. All order-\(g\)
one-field outputs are zero. Both original dotted input components and
all four-component external spinor entries are retained.

The finite bulk prescription sets to zero the finite gaugino kinetic
coefficient and the coefficient of the original
\(V^{\ddagger\mu}Q_-V_\mu\) term. These conditions are simultaneously
attainable in a full restored action, by the explicit canonical change
in [finite_normalization.md](finite_normalization.md). They are not an
assumption that all antifield counterterms vanish. The earlier
antifield-free kinetic restoring condition alone would not have fixed
this source answer.

For illustration, retain the ordered external gauginos
\(\bar\lambda^C_{\dot c}(u),\bar\lambda^D_{\dot d}(v)\).
The complete coefficient for
\(\mathfrak f^A\bar\lambda^B_{\dot a}\), in units
\(g^2/(16\pi^2)\), is

\[
\begin{aligned}
&F_{Axy}F_{Dxy}\delta_{BC}\delta_{\dot c\dot a}
  \epsilon_{\dot d\dot b}v_{+\dot b}
-F_{Axy}F_{Cxy}\delta_{BD}\delta_{\dot d\dot a}
  \epsilon_{\dot c\dot b}u_{+\dot b}\\
&\quad+\frac13F_{ACx}F_{BDx}\epsilon_{\dot c\dot d}
  (u_{+\dot a}+2v_{+\dot a})
+\frac13F_{ADx}F_{BCx}\epsilon_{\dot c\dot d}
  (2u_{+\dot a}+v_{+\dot a}).
\end{aligned}
\]

Here \(F_{ABC}=\operatorname{tr}(t_A[t_B,t_C])\) is the
repository's original colour tensor. The first line is the original
one-site contribution and remains in the answer. The standard factor
\(1/2\) converts the ordered two-fermion amputated coefficient to
its local density.

Each triangle density records the original source momenta as exact
linear functions of its three Feynman parameters. Every ordered
derivative contributes its corresponding original momentum factor.
The resulting polynomial is integrated by

\[
\int_{x_i\geq0,\,x_0+x_1+x_2=1}
x_0^{a_0}x_1^{a_1}x_2^{a_2}\,dx_1dx_2
=\frac{a_0!a_1!a_2!}{(a_0+a_1+a_2+2)!}.
\]

This evaluates every finite derivative word, including repeated and
noncommuting covariant derivatives. The connection-position terms are
generated before their exact cancellation in these output channels.
There is no assumed maximum derivative order. The finite word fixtures
check the implementation separately from the all-word proof.

The unrestricted Feynman-parameter computation and an independent
denominator-Taylor computation agree as complete zero-derivative
tensors. The exact integer backend checks overflow before contraction;
no physical coefficient is recovered from a floating-point estimate.

## 2. Complex representations and the Majorana source correction

Use the manuscript generators \(t_A=i\rho_A\) in the matter
covariant derivative. For the original source

\[
\bar\phi_i(\psi_+^i+i\sqrt2\,\bar F^{\ddagger i}),
\]

the [direct BMHV calculation](chiral_recovery.md) gives the recovered
one-loop two-gaugino term

\[
\boxed{\frac{i\sqrt2g^2}{16\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.}
\]

This coefficient required a second calculation. In units
\(i\sqrt2g^2/(16\pi^2)\), the raw supersymmetry triangle has colour
coefficient \(\operatorname{tr}(\rho_A^T\rho_B)\), which depends
on the chosen complex basis. The separately computed ordinary gauge
breaking fixes a finite source correction whose supersymmetry variation
has coefficient
\(-\operatorname{tr}(\rho_A\rho_B)
-\operatorname{tr}(\rho_A^T\rho_B)\).
Their sum is

\[
\operatorname{tr}(\rho_A^T\rho_B)
-\operatorname{tr}(\rho_A\rho_B)
-\operatorname{tr}(\rho_A^T\rho_B)
=\operatorname{tr}(t_A t_B).
\]

The finite source term itself is

\[
\frac{i\sqrt2g^2}{32\pi^2}
\left[\operatorname{tr}(\rho_A\rho_B)
 +\operatorname{tr}(\rho_A^T\rho_B)\right]
V^A_{+\dot a}\bar\lambda^{B\dot a}.
\]

Its ordinary ghost–gaugino variation and the associated connected
ghost bridge are checked before any external momentum is specialized.
The source's antifield completion is included. Every possible finite
bulk antibracket retains a matter field, so none changes this pure
two-gaugino coefficient at one loop.

For nonzero cubic \(\bar W\), the source is not classically closed:

\[
Q_0[\bar\phi_i(\psi_+^i+i\sqrt2\bar F^{\ddagger i})]
=-i\sqrt2\bar\phi_i\frac{\partial\bar W}{\partial\bar\phi_i}
=-3i\sqrt2\bar W.
\]

The completed source and this classical partner are both included in
the graph census. All 186 candidate words containing \(W\) or
\(\bar W\) are excluded from the particular two-gaugino output by
their original field species. This establishes the displayed gauge
coefficient with these couplings present, without asserting that the
other outputs are independent of them.

An explicit chiral example is
\(\mathcal R=\mathbf{10}\oplus\overline{\mathbf5}
\oplus\mathbf5_H\oplus\overline{\mathbf5}_H\) of \(SU(5)\).
The certificate checks all 576 representation commutators, all 13,824
cubic anomaly entries, and all gauge variations of both nonzero
invariants \(\mathbf{10}\,\mathbf{10}\,\mathbf5_H\) and
\(\mathbf{10}\,\overline{\mathbf5}\,\overline{\mathbf5}_H\).
Its quadratic trace is six times the fundamental trace.

### Nonlinear chiral sources

[The open-colour calculation](chiral_generalized.md) replaces the source
coefficient \(\bar\phi_i\) by any covariant polynomial
\(\bar h_i(\bar\phi)\). Its calculated leading two-gaugino output is

\[
\frac{i\sqrt2g^2}{16\pi^2}
\frac{\partial\bar h_i}{\partial\bar\phi_j}
(t_A t_B)^i{}_j
\bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.
\]

All eight original directed matrix words are kept before the Majorana
matchings are summed. The separate gauge-source correction cancels the
transpose-dependent word. The nonzero order-\(g\) ordinary source pole,
its covariant zero variation, the pure-gauge bridge and the classical
superpotential partner are separately checked. The finite prescription
sets independent homogeneous source and partner terms to zero; the
[independent review](chiral_generalized_source_review.md) exhibits a
nonzero alternative finite-source variation, so no scheme independence
of the full representative is asserted.

For the source \(\bar W\bar\phi_i(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\),
the answer includes both
\(\bar W\operatorname{tr}(t_A t_B)\) and
\(\bar\phi_i(t_A t_B)^i{}_j\partial\bar W/\partial\bar\phi_j\).
The second term is the contraction into \(\bar W\) itself. The original
open-colour computation has 772 checks, the independent Majorana and
polynomial calculation 5,093, and the independent ordinary-source
pole/normalization calculation 296.

## 3. Complete leading two-loop coefficients

### Three field strengths

[The exact result](two_loop_exact_result.md) gives the complete
antifield-degree-zero coefficient of
\(s_2(\mathfrak f^A\mathfrak f^B\mathfrak f^E)\) at \(g^3\),
with external \(\bar\lambda^C(p),V^D(v)\). Its six original colour
factors have signs \((+,-,-,+,-,+)\). In the full four-tensor basis
specified there, their common finite coefficient vector is

\[
\frac{i g^3}{(16\pi^2)^2}
\left(\frac1{384},\frac{271}{3456},0,\frac1{24}\right).
\]

Both equation-of-motion tensors remain present. Before overall minimal
subtraction the corresponding vector is
\(i g^3(0,-7/288,0,0)/[\epsilon(16\pi^2)^2]\).
Every auxiliary-mass logarithm and zeta coefficient cancels. The bare
\(\Delta_0\) family sums to zero.

The complete audit accounts for **26,544 original Wick contractions**.
Exact ordinary-action relabellings give 7,362 representatives; proved
massless and explicit external-hat-momentum zeros remove 5,676.
Transporting every free source colour gives 269 source orbits, alongside
72 breaking representatives. A fresh run recomputing all 341 without
checkpoint inputs reproduces the entire audit byte for byte. The
independent orbit and Taylor-bound review has 17,189 checks; full tensor
reconstruction has 960, checking all sixteen original entries at every
external bidegree.

The [source/partner theorem](chiral_source_matching.md) closes the
remaining identification for this component. It retains the coloured
classical partner, enumerates every allowed ordinary source-pole family,
proves that pole extraction commutes with its continued variation, and
checks the zero remaining graphs of the extra finite open-hat terms.
The [lowest-coupling ordinary source calculation](two_loop_source_low_order.md)
removes the mixed first-order bulk/source bracket. The finite bulk and
complete action-breaking counterterm field insertions are independently
zero. Thus no additional finite source/partner coefficient is left in
this component in the declared source prescription. Other components of
the full charge and the joint physical-current normalization remain
outside this result.

### Two field strengths and one gaugino

The [complete mixed result](two_loop_mixed_result.md) calculates
\(s_2(\mathfrak f^A\mathfrak f^B\bar\lambda^E_{\dot a})\)
at \(g^3\), with ordered outputs
\(\bar\lambda^C(p),\bar\lambda^D(v)\). Its eight barred
covariants have the momentum triples

\[
(p,p,p),\ (p,p,v),\ (p,v,p),\ (p,v,v),\
(v,p,p),\ (v,p,v),\ (v,v,p),\ (v,v,v).
\]

For example, the first triple means
\(p_{+\dot a}
[\epsilon^{\dot b\dot c}p_{+\dot b}\bar\lambda^C_{\dot c}(p)]
[\epsilon^{\dot d\dot e}p_{+\dot d}\bar\lambda^D_{\dot e}(v)]\).
The full finite coefficients multiplying these covariants, in units
\(i g^3/(16\pi^2)^2\), are

| Original colour tensor | Coefficient vector in the displayed order |
| --- | --- |
| \(F_{ACx}F_{BDy}F_{Exy}\) | \((-7/432,\ 3/32,\ -1/36,\ -11/864,\ -11/864,\ 3/32,\ -1/36,\ -7/432)\) |
| \(F_{ACx}F_{Bxy}F_{DEy}\) | \((1/864,\ -3/64,\ 1/72,\ -1/48,\ 95/1728,\ -43/432,\ 1/24,\ -11/288)\) |
| \(F_{ADx}F_{BCy}F_{Exy}\) | \((7/432,\ -3/32,\ 1/36,\ 11/864,\ 11/864,\ -3/32,\ 1/36,\ 7/432)\) |
| \(F_{ADx}F_{Bxy}F_{CEy}\) | \((11/288,\ 43/432,\ -1/24,\ -95/1728,\ 1/48,\ 3/64,\ -1/72,\ -1/864)\) |
| \(F_{Axy}F_{BCx}F_{DEy}\) | \((1/864,\ -3/64,\ 1/72,\ -1/48,\ 95/1728,\ -43/432,\ 1/24,\ -11/288)\) |
| \(F_{Axy}F_{BDx}F_{CEy}\) | \((11/288,\ 43/432,\ -1/24,\ -95/1728,\ 1/48,\ 3/64,\ -1/72,\ -1/864)\) |

The coefficient is the ordered amputated two-fermion kernel; its local
density has the usual factor \(1/2\). No Jacobi quotient or field
equation is used. All logarithms and zeta terms cancel. The bare
action-breaking family contributes nontrivially in this channel;
its odd-source sign is included. Ten unreduced simple-pole colour rows
are recorded separately before overall minimal subtraction.

The [full Lorentz classification](two_loop_mixed_basis.md) has twenty
covariants: eight barred and twelve undotted. Two of the undotted
covariants have left spin \(5/2\) and would be missed by keeping only
spin \(3/2\). The [complete original-graph chirality proof](two_loop_mixed_chirality.py)
sets all twelve undotted coefficients to zero for arbitrary momenta.
One generic momentum pair alone has rank eighteen and cannot justify
that conclusion. All thirty-two original spinor entries are checked
after the separate theorem, including the zero entries.

The graph audit contains 19,536 original Wick contractions, 3,232
ordinary-action representatives, 1,488 explicit proved-zero records
and 872 evaluated source orbits. A fresh complete replay uses no
reference amplitude checkpoint and reproduces all 7,291,997
uncompressed audit bytes. The [independent reconstruction](two_loop_mixed_reconstruction_review.md)
reaggregates every individual graph, compares all 340 nonzero raw
entries, checks 5,632 original-entry identities and 880 coefficient
equalities, and proves both input exchange and output fermion
antisymmetry for arbitrary momenta.

The [source/partner matching](chiral_mixed_source_matching.md) and
[bulk-counterterm calculation](two_loop_mixed_bulk_counterterms.md)
retain the nonzero classical partner, the ordinary order-\(g\)
open source pole, genuine evanescent source families, the two-loop
one-field antifield sector and the mixed action/source bracket.
The finite counterterm contribution cancels only after combining
the ordinary bubble and its whole source pole. This closes this
component in the same declared finite normalization; it does not
determine the remaining components of the two-loop charge.

Products of two external hatted spinor chains also needed a separate
proof. The [15,027-check branch certificate](two_loop_mixed_hat_certificate.md)
eliminates every possible pair of rank-three state bilinears through
the exact adjacent hatted-slash identity before integration. Thus the
general state ambiguity discussed below does not enter this mixed
coefficient.

### The other two cubic inputs require higher hatted ranks

The [complete bounded assessment](two_loop_remaining_obstruction.md)
checks the original \(f\bar\lambda^2\) and \(\bar\lambda^3\)
input families at the same loop and coupling orders. The compulsory
constant-to-constant fermion path kills their scalar contributions,
but does not kill every original tensor. An original
\(\Delta_{\rm bar}\) insertion with two hatted gaugino-vector
vertices has a nonzero numerator multiplying two rank-three state
bilinears. The full hatted Gaussian retains their product with a
nonzero covariance determinant. Both source cases are checked in
every original spinor entry, with all colours, Wick multiplicities
and signs retained.

This 55,660-check certificate proves that the previous scalar-path
argument cannot settle these remaining inputs. It does not evaluate
their complete integrals or assert a nonzero restored coefficient.
Their full source forests and matching must retain the higher-rank
sector until its cancellation or continuation is determined. The
published one-loop arbitrary-derivative result remains covered by
its stricter bound of at most five hatted letters.

One required source gate is now closed separately. The
[ordinary barred-gaugino pair calculation](two_loop_barlambda_pair_source.md)
proves that its complete order-\(g\) one-vector bubble and
gauge-antifield/mixing insertion vanish with arbitrary external
hatted momentum. Its full coloured gauge partner is retained.
The ordinary gauge Ward identity and the complete rigid-zero local
source census then exclude the candidate order-\(g^2\) rank-three
two-hatted-vector source pole. The 165-check packet leaves the
two-fermion and rigid-degree-one source poles, their continuations,
and the complete two-loop higher-rank sum uncomputed.

### Earlier integral and subgraph calculations

[two_loop_delta.md](two_loop_delta.md) evaluates the original bare
\(\Delta_0\otimes\mathfrak f^3\to\Lambda,V\) family at
coupling degree three. All 288 labelled attachments in its three
species skeletons vanish. In the primitive skeleton every one of
the four vector polynomials vanishes after the complete Gaussian
contraction, for arbitrary Schwinger parameters and external momenta.
In the nested skeleton a nonzero open hatted numerator is retained
until its odd outer integral vanishes.

[two_loop_primitive.md](two_loop_primitive.md) evaluates a nonzero
tensor coefficient of one labelled original
\(E_{\mathfrak f}\mathfrak f\mathfrak f\) graph. Exact Clifford
identities reduce all sixteen original output entries to two tensors.
The convergent coefficient is

\[
\int_0^1\frac{1+A}{144}\,dA=\frac1{96},
\]

and its original action and Wick factor is \(-g^3/48\). Thus the
displayed tensor in that note has bare coefficient
\(-g^3\sum_{X,Y}F_{ADX}F_{XBY}F_{YCE}/[4608(16\pi^2)^2]\).
The other tensor has a proper source subdivergence. Its cutoff constant
is not substituted for its dimensional finite part. This single
bare calculation leaves that boundary visible.

[two_loop_source_forest.md](two_loop_source_forest.md) completes the
same labelled graph's source forest with full hatted subgraph-external
momenta. The nonzero open source pole is retained until it is sewn into
the remaining graph. The two original tensors have finite coefficients

\[
\boxed{\frac{19}{864},\qquad\frac1{96}}
\]

before multiplying by the original factor
\(-g^3\sum_{X,Y}F_{ADX}F_{XBY}F_{YCE}/[48(16\pi^2)^2]\).
For the first tensor the calculation gives

\[
\left[\frac1{72\epsilon}+\frac{59}{864}
      -\frac1{36}\log\frac{p^2}{\mu^2}\right]
+\left[-\frac1{36\epsilon}-\frac5{108}
      +\frac1{36}\log\frac{p^2}{\mu^2}\right]
+\frac1{72\epsilon}
=\frac{19}{864}.
\]

The finite source subtraction is the explicitly prescribed lower
insertion, and the last term is the overall minimal counterterm.
The nonlocal logarithm cancels exactly. This is one original labelled
graph, with all its proper source subgraphs accounted for; it does not
include the other source placements or the full physical graph sum.

The [complete local tensor analysis](derivative_forest_review.md)
and [exact recovery certificate](derivative_q2_ansatz.json) give four
independent momentum tensors for each unreduced colour tensor in
the leading \(\mathfrak f^3\to\bar\lambda V\) coefficient.
All original spinor and vector entries remain present. Two of the
four structures contain the gaugino equation-of-motion polynomial;
they cannot be determined from data that set that polynomial to zero.
The exact coefficient recovery uses unrestricted non-null momenta.
No numerical graph coefficient is inferred from this kinematic result.

[two_loop_masters.md](two_loop_masters.md) evaluates the nested
denominators

\[
k^2(k-q)^2q^2(q-p)^2
\]

and their full tensor counterterms. With the stated minimal
subtraction prescription, the finite scalar coefficient is

\[
\frac1{(16\pi^2)^2}
\left[\frac12\log^2\frac{p^2}{\mu^2}
-3\log\frac{p^2}{\mu^2}+\frac{11}{2}\right].
\]

The two original hatted numerators give, respectively,

\[
\hat q^2:\quad \frac{7p^2}{72(16\pi^2)^2},
\qquad
\hat k\cdot\hat q:\quad \frac{7p^2}{144(16\pi^2)^2}.
\]

An open rank-two evanescent Clifford insertion sewn through this
integral gives the finite coefficient \(1/(16\pi^2)^2\).
Deleting the open word at the one-loop subgraph stage gives zero.
These are actual subtracted integrals; they are not coefficients of
the complete physical supercharge.

[chiral_open_selfenergy.md](chiral_open_selfenergy.md) computes the
ordinary one-loop gaugino subgraph with both original Majorana indices
open and with its external momentum allowed to have hatted components.
In the original conventions its pole is

\[
-\frac{ig^2}{16\pi^2\epsilon}
 F_{Cxy}F_{Dxy}\,
 C_d(\bar{\not p}+\hat{\not p}).
\]

The counterterm insertion has the opposite sign. A physical-external-leg
calculation would not determine the hatted term needed when this
subgraph is inserted into the second loop.

[chiral_open_gauge.md](chiral_open_gauge.md) separately computes the
full vector and ghost poles. The vector-loop, ghost-loop and Majorana-loop
coefficients of its transverse pole are obtained from the original
vertices, with the complete sum

\[
\left.\Gamma^{(1)}_{V_M^C V_N^D}\right|_{1/\epsilon}
=\frac{g^2F_{Cxy}F_{Dxy}}{16\pi^2\epsilon}
\bigl[(\bar p^2+\hat p^2)\delta_{MN}-p_Mp_N\bigr].
\]

It includes the auxiliary gauge-mass subtraction and its separate
line-dependent mass formula for an infrared rearrangement.

[two_loop_bulk_forests.md](two_loop_bulk_forests.md) proves that the
ordinary antifield-free bulk counterterm cographs in the leading
\(E_{\mathfrak f\mathfrak f\mathfrak f}\to\Lambda,V\) channel
vanish. The full gaugino and vector tensors reduce the linear-source
cograph to an exact zero bubble. The nonlinear evanescent-source term
is checked separately using the mixed hatted/barred vector tensor.
The complete coupling-degree and species census has eighteen cases.
This does not set proper source, finite restoring or antifield
counterterms to zero.

The [exact denominator kernel](forest_taylor.md) retains both
\(2\hat k\cdot\hat q\) and \(\hat q^2\) when expanding an
inner line in an outer loop momentum. It supplies open metric edges and
momentum nodes for subsequent sewing. The [exact full two-loop engine](two_loop_exact_engine.md) now incorporates
this correction, including all denominator-owned hatted momentum nodes.
Its ordinary one-loop regression regenerates all 76 original contractions
and matches the independent unrestricted Feynman-simplex calculation.

The concurrent [Stage 26 two-loop contribution](../stage26/twoloop/README.md)
is preserved, including its recorded numerical momentum-point outputs.
An [audit of its actual denominator function](chiral_forest_audit.md)
finds that it omits precisely these two hatted terms. The resulting open
gaugino pole has relative barred/hatted coefficients \((1,2)\)
instead of \((1,1)\). The engine's global hatted-cycle contractions
are retained and are separately checked. The effect of the denominator
omission on its reported particular on-shell class is not yet evaluated;
the audit does not claim that the final reported number changes.

The [full field-part census](two_loop_census.json) has 17,898 connected,
tadpole-free, one-particle-irreducible labelled attachments in 306
species skeletons. The required proper source subcounterterms are not
provided by a table of one-loop answers with physical external legs:
their hatted external momenta and open spinor words must be retained
before reinsertion. These open forests are retained in the completed
exact sum above. The earlier 17,898 census excludes tadpoles; the complete
26,544 enumeration retains them as explicit proved-zero records.

## 4. Recovery at arbitrary loop order

[recovery.md](recovery.md) gives the full ordinary-insertion recursion.
Here \(R^{(n)}\mathcal O\) is the ordinary renormalized
one-particle-irreducible insertion at loop degree \(n\), and
\(\Gamma^{(n)}\) is the restored bulk action at that degree.
After the known nonlocal terms are combined, their local Ward
coefficient is

\[
s_n\mathcal O
=\sum_{a=0}^n(\Gamma^{(a)},R^{(n-a)}\mathcal O)
-\sum_{a=1}^nR^{(a)}s_{n-a}\mathcal O.
\]

No unknown \(s_n\) is inserted in the graphs on the right. The
local result is reconstructed before it is used in the next ordinary
insertion. A geometric inverse of the nonlocal insertion map is not
used. The separate finite local source-change formula is implemented
with its full noncommuting order.

The complete two-loop action breaking includes

\[
(S_d,S_{\mathrm{ct},d}^{(2)})
+\frac12(S_{\mathrm{ct},d}^{(1)},S_{\mathrm{ct},d}^{(1)}).
\]

The quadratic term is necessary when the original antifield
counterterms are present. The open Clifford engine preserves all
antisymmetric words until they are sewn into the remaining graph.
For example,

\[
\Gamma^{[mn]}\Gamma_{[mn]}
=-(d-4)(d-5)=-2\epsilon-4\epsilon^2,
\qquad d=4-2\epsilon.
\]

The finite coefficient in its product with a double pole depends on
the \(\epsilon^2\) term. The implementation checks complete open
matrices, not only their terminal scalar contractions.

Two distinct external fermion chains require more information than
one sewn matrix word. The original scalar normalization of the
commuting hatted spinor does not determine a rank-three bilinear
contracted with another rank-three bilinear. The exact
[quartic Clifford identity](chiral_hat_state.md) exhibits equally
normalized states with contracted values \(42\) and \(0\).
[recovery_two_chains.py](recovery_two_chains.py) retains every allowed
antisymmetric rank and rejects a Laurent calculation with unspecified
state tensors. Its 2,078 exact checks compare the full matrix
contractions of 664 complete word/cut patterns and 24 relative rank-four
permutations in three states. These integer-dimensional checks do not
assign a dimensional continuation. The leading mixed graph family has
its own complete numerator proof that every additional rank-three
coefficient vanishes; that proof is not extended to arbitrary orders.

[chiral_many_chains.py](chiral_many_chains.py) extends the terminal
calculation to any finite number of original fermion chains.
Every original dummy index has total incidence two, so complete
metric contractions produce closed metric cycles or edges between
antisymmetric state tensors. The algorithm retains their full
contraction graphs, all slot-permutation signs and every allowed
rank. Disconnected components factor exactly; connected three- and
four-chain tensors are not replaced by products of two-chain
contractions. A sign-reversing graph automorphism gives an exact zero.
The [proof and independent matrix checks](chiral_many_chains.md)
cover the general finite algorithm and explicit three-, four- and
six-chain examples, with 8,394 exact checks. A Laurent calculation rejects missing state data
even when a supplied continuation introduces a different unresolved
state tensor.

The [regular-module calculation](chiral_regular_module.md) also checks
a possible continuation of the scalar word functional. It succeeds
on bare Clifford words but fails to identify the original open-source
normalization with a single normalized cyclic trace after source
sewing. All 1,757 checks and the general finite-module argument are
recorded. No all-loop source prescription is adopted from that
construction. These explicit failures prevent the recovery algorithm
from silently assigning values to missing evanescent source data.

## 5. Reproduction and review

The verified environment is Python 3.12.14 with the versions in
[requirements.txt](requirements.txt). Run from the repository root:

```bash
python -m pip install -r stage28/requirements.txt
python stage28/run_all.py --check
```

Each program runs in a fresh interpreter. The check regenerates and
compares recorded output byte for byte. The derivative driver performs
its raw graph regeneration in isolated temporary copies and does not
depend on a pickle cache. Individual lanes can be run with
`--lane recovery`, `--lane chiral`, `--lane two-loop`,
`--lane exact-two-loop`, `--lane mixed-two-loop`, or `--lane derivatives`.
Both complete two-loop lanes recompute their full sums without reference
checkpoints; the losslessly compressed audits are compared using their
uncompressed exact bytes. The mixed lane first repeats the complete
one-loop gate for its memory-conscious tensor attachment order.

Read [review.md](review.md) and the separate
[derivative review](derivative_review.md) and
[two-loop tensor/forest review](derivative_forest_review.md) for the issues found and
corrected during the internal audit. These are internal checks and
are not counted as an external referee or a new G3 score.
