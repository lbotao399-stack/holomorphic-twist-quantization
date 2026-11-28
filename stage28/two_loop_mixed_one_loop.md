# Independent one-loop gate for the mixed three-factor source

The new mixed-channel source builder and the frozen exact graph engine
reproduce the independently calculated one-loop pair densities for
\[
\mathfrak f^A\mathfrak f^B\bar\lambda_{\dot a}^E
\longrightarrow \Lambda^C,\Lambda^D,V^F
\]
at coupling degree two.

[two_loop_mixed_one_loop.py](two_loop_mixed_one_loop.py) and its
[complete certificate](two_loop_mixed_one_loop.json) pass **14,376**
exact comparisons. For each original input dotted index there are
336 original evanescent-source contractions and 96 original
action-breaking contractions, grouped into 184 ordinary-vertex
representatives.

Every original output axis has four entries, so all 64 ordered
spinor/spinor/vector entries are retained. The input dotted
indices are checked separately. All colour factors remain literal,
with no trace or Lie-algebra relation imposed.

## Independent density used for comparison

The comparison uses the already frozen full-simplex pair calculations.
The correct three-factor formula is the full
\(Q_1(\mathfrak f^A\mathfrak f^B)\bar\lambda^E_{\dot a}\),
plus the genuine two-site parts of
\(\mathfrak f^A Q_1(\mathfrak f^B\bar\lambda^E_{\dot a})\)
and
\(\mathfrak f^B Q_1(\mathfrak f^A\bar\lambda^E_{\dot a})\).

The first term already contains both unary \(Q_1(\mathfrak f)\)
contributions. The fixed-input-gaugino colour-delta rows in the
other two pair densities are precisely those duplicated unary
terms and are excluded there. They are not removed from the full
answer.

The ordered external gaugino assignment is explicit: assigning
the untouched input barred gaugino to the first external
gaugino instead of the second introduces the original Wick
minus sign. The pinned action-breaking insertion also has
the source-first minus sign because the original source is odd.
Its expected contribution has 64 nonzero colour/degree/component
entries per input dot, so the sign test is nonvacuous.

## Momentum and Laurent comparisons

The external momenta, in their original order, are
\[
(1,2,-1,3),\qquad
(2,-1,3,2),\qquad
(-1,3,2,1).
\]
All six nonnegative external-degree distributions of total
degree two are compared separately. The frozen pair
polynomials are evaluated exactly at these unrestricted
non-null momenta, and the original three-factor graphs are
independently integrated through the exact denominator and
Laurent pipeline. Every ordinary pole and scalar logarithm
is also compared, including its zero tensor.

This is an engine and source-builder regression at the
displayed exact momenta. It is not a reconstruction of an
unknown momentum polynomial from fitted values.

## Why the one-loop terminal hatted-word rule is sufficient here

Before terminal Clifford evaluation, a local subclass records
every hatted word and its hatted momentum count. Every
one-loop branch satisfies at least one of the following
exact conditions:

1. Its total hatted momentum rank is odd, so its complete
   hatted Gaussian integral is zero.
2. One physical hatted-spinor chain has exactly one Clifford
   letter. Its original identical-constant-spinor bilinear
   is zero pointwise.
3. Every remaining word has length zero or two.

For the third case, the original hatted transpose identity
and Clifford anticommutator give
\[
\eta^{\mathsf T}C_{\rm hat}\Gamma^m\Gamma^n\eta
=-\delta^{mn}\eta^{\mathsf T}C_{\rm hat}\eta.
\]
Its antisymmetric rank-two part is zero. Thus scalar pairing
within each chain is exact for every branch surviving the
first two tests.

The full recorded census includes length pairs \((3,1)\)
with two hatted momenta, and \((3,2)\) with three hatted
momenta. The first has a literal rank-one zero bilinear;
the second has odd hatted momentum rank. There is no
surviving pair \((3,3)\) or longer word. The assertion
is checked for every original numerator branch, before
the terminal routine can remove a word.

This argument is specific to the one-loop regression.
It does **not** validate scalar pairing separately within
multiple fermion chains at two loops. Antisymmetric
hatted words that can contract across two chains must
be retained in that higher-order calculation.

```bash
python stage28/two_loop_mixed_one_loop.py --check
```
