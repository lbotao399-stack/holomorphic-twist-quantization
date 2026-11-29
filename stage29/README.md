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

**Output-scope correction from Stage 30.** The two-loop terminal
Clifford reducer in the raw and proper-forest zero calculations
closes each final hatted spinor row against the fixed source state.
Its \(4\times4\) fermion output arrays retain the original barred
spinor entries, but do not leave both hatted output rows open.
The calculated contracted coefficients remain valid. They do not
prove that the unrestricted continued two-output tensor vanishes.
In particular the [new ordinary open source pole](../stage30/q2_outer_source_pole.md)
has a nonzero rank-three/open-rank-two tensor, whose supersymmetry
variation adds an independent open rank-one row.
The ordinary one-loop pair source pole below was calculated with its
output rows open and is not affected by this scope correction.

| Requested calculation | New evaluated result | Remaining identification |
| --- | --- | --- |
| General \(\mathcal N=1\), derivative-dependent \(Q_1\) | Complete leading \(g^2\) two-antichiral-gaugino coefficient of the gauge-singlet completed matter source for every independently distributed ordered derivative word; full ordinary source/partner and finite hatted matching; explicit factorial formula | Other output channels and coupling monomials, higher coupling degrees, and joint physical-current identification |
| General \(\mathcal N=1\), two-loop source renormalization | Complete ordinary one-loop \(g^2\) barred-gaugino-pair to two-gaugino source pole, with the two output hatted spinors open; all sixteen original contractions | Rigid-degree-one source blocks, finite source/partner normalization, other matter outputs |
| Remaining pure-SYM two-loop cubic sources | Complete raw and strict-pole-prepared local zeros for the stated terminal fixed-hatted-state contractions of the field-strength/two-gaugino and three-gaugino sources; every original barred spinor entry and source dotted assignment | Fully open hatted output tensors, finite restoring insertions, source/partner matching, matter contributions, added derivative words, higher coupling degrees, and physical-current identification |
| Three-loop and all-loop dimensional forests | Exact Gamma-function formula and proper-forest recursion for a specified nested scalar family carrying a passive open tensor; complete three-loop finite coefficient and same-chain evanescent sewings | This is a reusable integral family, not a complete original-theory \(Q_3\) amplitude |

## 1. Arbitrarily distributed matter derivatives

[The completed all-word proof](chiral_derivative_higher_density.md)
recovers the pure-\(g^2\), two-antichiral-gaugino coefficient of

\[
\left(D_{+\dot a_1}\cdots D_{+\dot a_r}\bar\phi_i\right)
\left[D_{+\dot b_1}\cdots D_{+\dot b_s}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\]

for every pair of finite ordered words. The normal products use minimal
poles, the calculated ordinary-gauge restoring source, zero independent
homogeneous finite source/partner terms, and translation-compatible
normalization. The differentiated classical partner is nonzero and is
included.

Every original anomaly triangle carries the two affine source momenta

\[
x_0p+(x_0+x_1)q,
\qquad (x_1+x_2)p+x_2q,
\qquad x_0+x_1+x_2=1.
\]

The note gives both the full amputated coefficient and a completely
evaluated subset/binomial/factorial formula for the local density. Every
simplex moment is exactly

\[
\int x_0^a x_1^b x_2^c\,dx_1dx_2
=\frac{a!b!c!}{(a+b+c+2)!}.
\]

The previously missing ordinary Ward calculation is now complete.
The full fermion and scalar triangle variations cancel pointwise on
both original Feynman triangles, with their separate nonzero tensors
retained. A numerator-degree and null-pairing proof covers every source
word; the potentially dangerous degree-two angular coefficient vanishes
before multiplication by the shifted denominator, including its hatted
part. Every actual connection position matches its full nonlocal partner
by exact beta/gamma moments. The ordinary finite hatted source residue
cancels the transpose-colour part of the computed restoring source.
The antifield and remaining hatted-source possibilities are checked.

For example, the recovered one-derivative result is

\[
s_1\!\left[(D_{+\dot a}\bar\phi_i)
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\Big|_{g^2,\,\bar\lambda\bar\lambda}
=\frac{i\sqrt2g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}(t_A t_B)
\partial_{+\dot a}
\bigl(\bar\lambda^A_{\dot c}\bar\lambda^{B\dot c}\bigr).
\]

[The explicit two-derivative calculation](chiral_derivative_higher.md)
retains all three derivative placements, their full ordinary source
poles, the nonlocal partners and their finite regulator corrections.
[The original triangle packet](chiral_derivative.md) and
[one-derivative source matching](chiral_derivative_matching.md) remain
independent checks. The all-word proof uses no reduced-field amplitude,
field equation, fixed external polarization, or heat-kernel coefficient.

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

## 3. The two remaining original cubic-source local terms

The new proper-forest calculations and exhaustive original chirality
censuses now cover both sources:

| Original source and output | Local momentum degree | Wick contractions per dotted assignment | Dotted assignments | Raw sum | Each strict proper-forest sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(\mathfrak f^A\bar\lambda^B\bar\lambda^E\to\Lambda^C,V^D\) | 3 | 5,832 | 4 | 0 | 0 |
| \(\bar\lambda^A\bar\lambda^B\bar\lambda^E\to\Lambda^C,\Lambda^D\) | 2 | 11,520 | 8 | 0 | 0 |

Both are mass-independent local Taylor coefficients at \(g^3\), in the
original pure gauge-multiplet vertex pool. Every original colour and
spinor entry and all eight independent barred external momentum
components remain. The first source's evanescent-source and
original-action-breaking families cancel separately. The second has no
direct source defect.

For the first source, the [raw calculation](high_rank_sum.md) retains all
94 rank-three-capable branches in 51 graphs; the
[strict open-tensor forest calculation](high_rank_forests.md) keeps both
overlapping proper cycles. Their cancellation holds before the outer
scalar integration in all four dotted assignments. The independent
[complete chirality census](high_rank_four.md) accounts for all 9,340
original branches and proves that the eight rank-four-capable branches
have zero original barred tensors, so no uncomputed scalar or rank-four
coefficient remains.

For the [three-gaugino source](high_rank_gaugino.md), the corresponding
calculation retains 432 capacity branches in 216 graphs, including the
additional complete word pattern \((2,3,3)\). Its third even chain has
nonzero individual scalar and dimension-dependent terms, which cancel
only after the complete sums. The independent
[23,040-branch census](high_rank_gaugino_census.md) covers all surviving
terminal tensors and checks all 48 rank-four branches at all eight
source dotted assignments.

Every source counterterm is calculated in the open tensor algebra before
outer sewing. The original path audits include identity edges and
hatted-vector ownership. The omitted proper cycles have explicitly
verified scaleless original cographs. All complementary auxiliary-mass
powers with total zero remain in the forest sum. Formal state tensors
and outer dimension powers are retained until cancellation; no
continuation value is assigned to the rank-three state invariant.

These zeros include every raw original branch and its strict proper
pole subtractions in the stated local terms. Finite symmetry-restoring
insertions and the remaining source/partner identity still have to be
combined before identifying a complete \(Q_2\) coefficient. Chiral-matter
vertices and higher coupling degrees are separate calculations.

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

The default runner regenerates the analytic and all-word source
certificates, independent density/formula reviews, the complete
chirality and boundary censuses, and the independent original-graph and
moment-ledger checks for both cubic sources. Each lane runs in a fresh
interpreter. It imports original Python graph rules and needs no old
amplitude JSON checkpoint. Individual lanes can be selected with
`--lane`.

To additionally regenerate all full polynomial graph audits and moment
ledgers before their compressed-byte comparisons, run:

```bash
python stage29/run_all.py --full --check
```

These additional graph-replay lanes take longer. Fresh complete mixed-
dotted byte replays have also passed for the raw field-strength source,
its strict forests, and the three-gaugino source.

The independent reviews include
[the original matter calculation](chiral_derivative_review.md),
[two-derivative formulas](chiral_derivative_higher_review.md),
[the arbitrary-word density proof](chiral_derivative_higher_density_review.md),
[the ordinary source pole](source_pole_review.md),
[its higher-rank sewing](high_rank_review.md),
[raw graph reaggregation](high_rank_sum_review.md),
[raw routing and moment ledgers](high_rank_sum_embedding_review.md),
[strict source forests](high_rank_forests_review.md),
[the three-gaugino extension](high_rank_gaugino_review.md),
[its exhaustive census](high_rank_gaugino_census_review.md), and
[nested forests](nested_forests_review.md).
They are explicitly attributed internal AI reviews, not external peer
review. A finite check count is not substituted for an all-word or
all-graph proof; each proof states its completeness argument and scope.

The integration preserves both branches' original score assessments and
rubric without assigning new grades; [the score index](../SCORE.md) links
their exact original versions. The incoming engine optimization and the
original unrestricted Wick enumerator retain their separate declared
scopes; [the integration review](integration_review.md) records the
compatibility fix and fresh exact replay.
