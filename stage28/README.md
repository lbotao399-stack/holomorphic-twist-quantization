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
| Pure \(\mathcal N=1\) SYM \(Q_2\) | Exact two-loop masters, leading field-part graph census, all 288 bare breaking-source attachments zero, one original source graph with its full source forest, open bulk counterterms, and vanishing ordinary bulk cographs in the leading direct-source channel | Complete direct evanescent-source graph sum, global finite restoring/source insertions and antifield completion |
| General chiral matter \(Q_1\) | Original completed singlet source: gauge-restored two-gaugino coefficient for complex representations, with arbitrary invariant cubic \(W,\bar W\) allowed | Other matter-pair outputs and the nonlinear higher-coupling source restoration |
| Recovery at every loop order | Noncircular local Ward recursion, full quadratic Batalin–Vilkovisky counterterm breaking, and an exact open Clifford implementation | The original graph and source-counterterm coefficients required by that recursion |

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

## 3. What the two-loop calculation has established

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
momentum nodes for subsequent sewing. It is a reusable corrected kernel;
the complete original two-loop graph engine has not yet been rerun with
this replacement.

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
before reinsertion. This is the remaining computational boundary for
the leading physical \(Q_2\) coefficient.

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
`--lane recovery`, `--lane chiral`, `--lane two-loop`, or
`--lane derivatives`.

Read [review.md](review.md) and the separate
[derivative review](derivative_review.md) and
[two-loop tensor/forest review](derivative_forest_review.md) for the issues found and
corrected during the internal audit. These are internal checks and
are not counted as an external referee or a new G3 score.
