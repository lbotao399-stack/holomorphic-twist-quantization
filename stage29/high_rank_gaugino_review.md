# Independent review of the three-gaugino quadratic coefficient

## Conclusion and scope

The variable-chain extension in [high_rank_gaugino.py](high_rank_gaugino.py)
correctly retains the third even Clifford chain. I found no unresolved
error in the complete raw and strict proper-forest calculation of the
rank-three state coefficient in the mass-independent quadratic local
term of

\[
\bar\lambda^A_{\dot a}\bar\lambda^B_{\dot b}
\bar\lambda^E_{\dot e}\longrightarrow\Lambda^C(p),\Lambda^D(v),
\qquad g^3.
\]

All eight source dotted assignments, all original output entries and
colour tensors, and all eight barred momentum components are retained.
The raw coefficient and each strict proper-forest placement cancel
separately before the remaining scalar integration.

This calculation belongs to the original pure gauge-multiplet vertex
pool. It supplies neither the finite symmetry-restoring source
insertions nor the complete physical \(Q_2\). The independent full
terminal-rank census is in
[high_rank_gaugino_census.py](high_rank_gaugino_census.py).

## 1. The third chain is not an omitted factor

The new source uses the already reviewed open-forest algebra without
changing its Clifford reducer. That algebra expands each genuine
inner segment with all antisymmetric ranks, classifies only metric
components already closed at this open stage as internal dimension
factors, and then sews its two outer segments. Its loops iterate over
all paths; no two-chain restriction is present.

The new \((2,3,3)\) word pattern is included by the numerator
selector. The even two-letter chain is retained until terminal
evaluation. Its antisymmetric rank-two state bilinear vanishes, but
its scalar metric term need not vanish and can connect indices of
the other two chains.

Independent controls explicitly tested this distinction. For three
chains of lengths \((2,3,3)\), an isolated contracted two-letter
chain supplies minus one power of the hatted dimension. When its
closed contraction lies entirely in the open inner tensor, this
power is internal. When it is outside, or one endpoint lies outside,
the power is outer. All three exact assignments agree with the
implementation.

A separate cross-chain control is

\[
\sum_{a,b,c,d}
(s_0^{\mathsf T}\widehat C\Gamma_a\Gamma_b s_0)
(s_0^{\mathsf T}\widehat C\Gamma_a\Gamma_c\Gamma_d s_0)
(s_0^{\mathsf T}\widehat C\Gamma_b\Gamma_c\Gamma_d s_0)
=-\sum_{a,c,d}
(s_0^{\mathsf T}\widehat C\Gamma^{[acd]}s_0)^2.
\]

The full reducer returns exactly this nonzero formal state tensor.
Thus dropping the complete even chain would fail the control. No
dimensional continuation or numerical state value is used.

## 2. Forest boundaries and degree

The original boundary audit covers 2,592 complete spinor paths in 432
graph/proper-subgraph combinations and 336 hatted-vector ownership
cases. These include all identity edges. The same conditions required
for the earlier open reducer hold: no original outer segment interrupts
an inner segment, and no outer vector is falsely classified as an
internal closed contraction.

All 216 selected graphs have theta topology. The two retained proper
cycles overlap and occur separately. For every omitted third cycle,
the original routing explicitly gives a massless, externally unshifted
one-propagator tadpole after contraction. Its polynomial numerator
cograph is scaleless in the stated prescription. This is a checked
zero cograph, not a claim that the third cycle is absent.

The engine is instantiated with external degree two. Both the Laurent
records and the moment records retain every generated degree-two
monomial in eight independent momentum variables. The cubic selector
of the field-strength source is not reused. All complementary
auxiliary-mass powers with total zero are retained in the strict
forest bookkeeping.

The capacity screen deliberately includes some original barred-tensor
zeros. The independent census identifies 432 selected branches, with
12 even constant-pair branches already zero, leaving 420 surviving
rank-three-capable branches. This overinclusion cannot hide a missing
contribution; the original full numerator is evaluated for each.

## 3. Independent complete reaggregation

I parsed each of the eight compressed audits with a separate exact
SymPy accumulator, without calling the author's checker or graph merge
routine. Graph family, proper-subgraph placement, literal colour,
momentum exponents, epsilon order, scalar monomial, and original spinor
entries were kept distinct.

| Source dots | Nonzero Laurent entries | Nonzero raw moment tensors | Raw slots | Nonzero forest moment tensors | Forest slots |
|---|---:|---:|---:|---:|---:|
| 000 | 5,040 | 3,360 | 420 | 1,344 | 168 |
| 001 | 9,680 | 8,096 | 796 | 2,624 | 216 |
| 010 | 9,680 | 8,096 | 796 | 2,624 | 216 |
| 011 | 9,680 | 8,096 | 796 | 2,624 | 216 |
| 100 | 9,680 | 8,096 | 796 | 2,624 | 216 |
| 101 | 9,680 | 8,096 | 796 | 2,624 | 216 |
| 110 | 9,680 | 8,096 | 796 | 2,624 | 216 |
| 111 | 5,040 | 3,360 | 420 | 1,344 | 168 |

Every complete sum is zero. The separate pre-integration moment sums
therefore establish more than agreement of a finite Laurent
truncation. Every one of the 1,728 prepared individual graph poles also
has zero auxiliary-mass logarithm coefficient before the graph sum.

## 4. Independent witness normalization

The separately calculated massless kite has scalar prepared poles

\[
\frac1{12\epsilon^2}-\frac1{18\epsilon}.
\]

The original spinor, word and orbit factor gives the nonzero individual
three-gaugino-source pole

\[
\frac{i g^3}{(16\pi^2)^2}
\epsilon^{\dot b\dot e}\delta_{AD}
\sum_{x,y,z}F_{Bxy}F_{Cxz}F_{Eyz}\,
p^2\Lambda_-^C\bar\lambda^D_{\dot a}
\left(\frac1{48\epsilon^2}-\frac1{72\epsilon}\right)
\]

times the explicit rank-three state invariant. I compared both poles
as full quadratic polynomials for all eight source dotted assignments
and all sixteen output entries: all 256 comparisons pass.

I also recomputed the original witness signs directly from the frozen
numerator. Replacing the field-strength source by the three-gaugino
source changes the original Wick/colour sign from \(+1\) to \(-1\).
Its source-first action-breaking sign changes from \(+1\) to
\(-1\) as well. Their product is unchanged, agreeing with the
displayed massless normalization. No assumed Dirac orientation is
substituted for these original Majorana signs.

## 5. Practical boundary of the result

The prepared local quadratic coefficient is zero in the specified
original sector without choosing a continuation for the higher-rank
state tensor. This review does not equate that coefficient with the
entire nonlocal amplitude or with a restored physical charge. Finite
source/action insertions and the full source/partner Ward matching are
separate required calculations.
