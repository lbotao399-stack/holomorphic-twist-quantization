# Stage 29: derivative matter sources and open dimensional forests

This stage continues the calculation in the original BMHV dimensional
regularization prescription. It adds evaluated amplitudes and source
counterterms to Stage 28. It imports no holomorphic-twist amplitude as a
physical loop coefficient. Original spinor indices, colour tensors,
off-shell momenta, and evanescent source tensors remain in the declared
output blocks.

The complete general-theory physical \(Q_2\), \(Q_3\), and numerical
all-loop \(Q_n\) are not solved by this packet. The all-loop local Ward
recovery equations remain those of
[Stage 28](../stage28/recovery.md); their missing graph and source data
must actually be calculated. The present results supply several of those
data without replacing the complete Ward sum by an isolated graph.

## Results and precise scope

| Requested calculation | New evaluated result | Remaining identification |
| --- | --- | --- |
| General \(\mathcal N=1\), derivative-dependent \(Q_1\) | Complete leading \(g^2\) one-antiscalar-derivative source coefficient into two barred gauginos, including the ordinary source and classical partner; arbitrary total derivatives in the translated prescription; exact original triangle kernel for every finite ordered derivative distribution | Matching for independently distributed higher derivative words, other output channels, higher coupling degrees, and full joint physical-current identification |
| General \(\mathcal N=1\), two-loop source renormalization | Complete ordinary one-loop \(g^2\) barred-gaugino-pair to two-gaugino source pole, with the two output hatted spinors open; all sixteen original contractions | Rigid-degree-one source blocks, finite source/partner normalization, other matter outputs |
| Remaining pure-SYM two-loop higher-rank channels | Complete raw rank-three cancellation in the mass-independent cubic local Taylor coefficient of the field-strength/two-gaugino source, separately in both families and before scalar integration; exact integration and both proper subtractions of the original nonexceptional-momentum witness | Complete proper-forest sum, other tensor invariants and source outputs, prescribed state continuation, and finite restoring/current matching |
| Three-loop and all-loop dimensional forests | Exact Gamma-function formula and proper-forest recursion for a specified nested scalar family carrying a passive open tensor; complete three-loop finite coefficient and same-chain evanescent sewings | This is a reusable integral family, not a complete original-theory \(Q_3\) amplitude |

## 1. Matter derivatives

[The derivative calculation](chiral_derivative.md) gives the source
antiscalar and matter-fermion momenta on a common simplex as

\[
x_0p+(x_0+x_1)q,
\qquad
(x_1+x_2)p+x_2q,
\qquad x_0+x_1+x_2=1.
\]

Every ordered derivative contributes its original momentum factor. The
exact moments are

\[
\int x_0^a x_1^b x_2^c\,dx_1dx_2
=\frac{a!b!c!}{(a+b+c+2)!}.
\]

In particular one derivative on the two respective source factors gives
\(i(p+2q)_{+\dot a}/3\) and \(i(2p+q)_{+\dot a}/3\).
With one derivative on each factor, the four ordered momentum coefficients
are \(-1/6,-1/12,-5/12,-1/6\). Matrix ordering is kept correlated
with the momentum exchange of the two external gauginos.

The gauge-restoring source cancels the transpose-dependent Majorana
colour word. This is an exact original-graph result at every finite
derivative degree. The original classical partner also contains
\([Q_-,D_{+\dot a}]\), and its ordinary insertion is nonzero.

[The separate ordinary source/partner calculation](chiral_derivative_matching.md)
now completes one nontrivial derivative placement. In the original
minimal-pole prescription with the calculated gauge restoration and zero
independent homogeneous finite source/partner terms,

\[
\boxed{
s_1\!\left[(D_{+\dot a}\bar\phi_i)
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\Big|_{g^2,\,\bar\lambda\bar\lambda}
=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot a}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr).}
\]

The ordinary source pole is
\(-\sqrt2g^2\operatorname{tr}(\rho_A\rho_B)
\mathfrak f_{\mathrm{lin}}^A\bar\lambda^B_{\dot a}/(16\pi^2\epsilon)\).
Its supersymmetry variation matches the independently calculated partner
pole. The full nonlocal partner bubble and the finite hatted ordinary
source residue are retained. The relevant hatted-vector and antifield
source possibilities are checked in this output block.

The other first-derivative placement and arbitrary total derivatives
follow in the explicitly translation-compatible source normalization.
Higher independently distributed derivative words still need their
source/partner matching; their exact triangle kernel alone is not enough.

## 2. The ordinary source pole needed by two-loop graphs

[The complete source-pole calculation](source_pole.md) determines the
ordinary \(g^2\) pole of
\(\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}\) with two
gaugino outputs. The physical external-state check is

\[
\frac{2g^2}{16\pi^2\epsilon}
\epsilon_{\dot a\dot b}\epsilon_{\dot c\dot d}
\sum_x\left(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\right).
\]

The delivered counterterm is more than this physical check. It keeps
\(\Gamma^m\otimes\Gamma_m\) and
\(\Gamma^{[m}\Gamma^{n]}\otimes\Gamma_{[m}\Gamma_{n]}\)
with their open output spinors. The direct ordered-colour rank-two
counterterm has coefficient \(-1/(4\epsilon)\), in units
\(g^2/(16\pi^2)\). Its further sewing generates the rank-three
state tensor appearing in the outstanding two-loop calculation.

The same specified source-output block holds with general renormalizable
chiral matter: the additional matter vertices cannot provide its required
four action-vertex gaugino endpoints. This is not a statement that all
other source outputs are independent of matter or superpotential couplings.

## 3. The complete raw rank-three local coefficient

[The complete original-family calculation](high_rank_sum.md) sums all
5,832 original Wick contractions for the source
\(\mathfrak f^A\bar\lambda^B_{\dot b}\bar\lambda^E_{\dot e}\)
and the gaugino/vector output at \(g^3\). The coefficient of the retained
rank-three state invariant is exactly zero, separately in the evanescent
source and action-breaking families, for all four dotted assignments.

This calculation retains the mass-independent, total-momentum-degree-three
local Taylor coefficient with arbitrary barred external momenta. Its
94 capable propagator branches include the entire length-five Clifford
words and their rank-three terms. The complete graph records contain
3,136, 7,552, 7,552 and 3,136 nonzero scalar entries, respectively.

The stronger calculation keeps every scalar moment unevaluated and every
explicit \(d-4\) power formal. The 2,240, 6,976, 6,976 and 2,240 nonzero
individual graph-moment tensors cancel in 280, 656, 656 and 280 exact
moment slots. Both raw families are summed independently. Compressed
full graph audits and full pre-integration moment ledgers are delivered,
with independent entrywise reaggregation.

This zero does not include proper source forests or other Taylor degrees.
The eight rank-four-capable branches are outside this selected invariant.
It does not determine the fully restored \(Q_2\).

## 4. An original two-loop graph, including its proper forests

[The higher-rank integral](high_rank_kite.md) evaluates the original
five denominators

\[
k^2(p-k)^2(k-q)^2q^2(p-q)^2.
\]

The rank-three hatted numerator changes the scalar Gaussian exponent to
that of a six-dimensional kite. Both original open-tensor subgraph poles
are calculated before that scalar comparison. They agree with the
dimension-shifted scalar subtractions in this coefficient; that agreement
is not presumed for other graphs.

After both proper subtractions, its scalar coefficients are

\[
\frac{p^2}{(16\pi^2)^2}
\left[
\frac1{12\epsilon^2}-\frac1{18\epsilon}
-\frac1{12}\log^2\frac{p^2}{\mu^2}
+\frac59\log\frac{p^2}{\mu^2}-\frac{215}{216}
\right]
\]

through epsilon degree zero. The exact meromorphic expression is in the
derivation. The original word multiplies this scalar by minus one quarter
of its complete rank-three state invariant. Both its epsilon and epsilon-
squared continuation coefficients affect the finite answer. The note
also calculates the finite local difference between two explicit overall
source-subtraction conventions. Neither convention is silently equated
with the uncomputed fully matched physical source.

## 5. Three-loop nested forests

[The all-loop nested calculation](nested_forests.md) evaluates every
loop order of its stated denominator family by Gamma functions and nested
proper subtractions. Its complete three-loop scalar finite coefficient,
in units \((16\pi^2)^{-3}\), is

\[
-\frac16\log^3\frac{p^2}{\mu^2}
+2\log^2\frac{p^2}{\mu^2}
-\frac{19}{2}\log\frac{p^2}{\mu^2}
+17-\frac23\zeta(3).
\]

Terminal same-chain rank-two sewing leaves the exact local finite value
\(2/3\); rank-three sewing leaves \(2\). These are evaluated forest
coefficients, not values of \(Q_3\). The proof specifies where the open
tensor and its sewing partner sit relative to every proper subgraph.

## Reproduction and reviews

```bash
python stage29/run_all.py --check
```

The runner evaluates the five analytic calculation lanes in fresh
interpreters and compares their complete output with the recorded
certificates. It also verifies deterministic raw-audit packaging,
independently reaggregates all four raw graph sums, checks the momentum
routing against direct original graphs, and independently reaggregates
all four pre-integration moment ledgers. It imports original Python rules
from the existing branch and needs no old amplitude JSON checkpoint.
Individual lanes can be selected with `--lane`.

To additionally regenerate all four full raw polynomial audits and all
four full moment ledgers before their byte comparisons, run:

```bash
python stage29/run_all.py --full --check
```

These eight additional graph-replay lanes take longer than certificate
and independent-audit verification. The mixed dotted assignment also
has a fresh complete polynomial byte replay recorded in the review.

The independent reviews are
[matter derivatives and source matching](chiral_derivative_review.md),
[ordinary source](source_pole_review.md),
[its higher-rank sewing](high_rank_review.md), and
[nested forests](nested_forests_review.md), together with the separate
[raw-family reaggregation](high_rank_sum_review.md) and
[routing and moment-ledger review](high_rank_sum_embedding_review.md).
They are explicitly attributed
internal AI reviews. They are not external peer review. The calculations
retain their separate scopes; a passing finite certificate is not used
to declare an uncomputed graph family complete.

The integration preserves both branches' original score assessments and
rubric without assigning new grades; [the score index](../SCORE.md) links
their exact original versions. The incoming engine optimization and the
original unrestricted Wick enumerator retain their separate declared
scopes; [the integration review](integration_review.md) records the
compatibility fix and fresh exact replay.
