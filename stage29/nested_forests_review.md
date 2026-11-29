# Independent review of the nested dimensional forest calculation

Reviewer: internal AI agent `bmhv_sources`, independent of the author of
`nested_forests.py`. This is a mathematical and implementation review,
not an external human review.

## Findings

The exact bubble product, its telescoping, the proper-subgraph recurrence,
the positive-epsilon depth, and the stated three-loop coefficients are
correct for the specified denominator family. I independently recovered

\[
P_3=\frac1{6\epsilon^3}-\frac1{2\epsilon^2}
+\frac2{3\epsilon}
-\frac{L^3}{6}+2L^2-\frac{19L}{2}+17-\frac23\zeta(3)
+\text{terms of positive epsilon degree}.
\]

The rank-two and rank-three same-chain terminal finite coefficients are
respectively \(2/3\) and \(2\). They do not determine a coefficient of
the physical supercharge.

## 1. Independent expansion through the required depth

At \(L=0\), direct expansion of the individual Gamma-function bubbles
gives the following coefficients, before any forest subtraction:

\[
\begin{aligned}
B_1={}&\frac1\epsilon+2
+\epsilon\left(4-\frac{\zeta(2)}2\right)
+\epsilon^2\left(8-\zeta(2)-\frac73\zeta(3)\right)
+\text{higher epsilon degrees},\\
B_2={}&\frac1{2\epsilon^2}+\frac5{2\epsilon}
+\frac{19}2-\frac{\zeta(2)}2
+\epsilon\left(\frac{65}2-\frac52\zeta(2)-\frac{16}3\zeta(3)\right)
+\text{higher epsilon degrees},\\
B_3={}&\frac1{6\epsilon^3}+\frac3{2\epsilon^2}
+\frac1\epsilon\left(\frac{55}6-\frac{\zeta(2)}4\right)
+\frac{95}2-\frac94\zeta(2)-\frac{29}6\zeta(3)
+\text{higher epsilon degrees}.
\end{aligned}
\]

These expansions were derived separately from the author's
`exponential_series` routine. Reintroducing the scale multiplies each
\(B_j\) by \(e^{-j\epsilon L}\). The first two counterterms are

\[
C_1=-\frac1\epsilon,\qquad
C_2=\frac1{2\epsilon^2}-\frac1{2\epsilon}.
\]

Thus the complete three-loop preparation is independently

\[
P_3=B_3-\frac{B_2}{\epsilon}
+\left(\frac1{2\epsilon^2}-\frac1{2\epsilon}\right)B_1.
\]

At \(L=0\), its finite rational contribution is
\(95/2-65/2+4-2=17\). Its \(\zeta(2)\) coefficient is
\(-9/4+5/2-1/2+1/4=0\), and its \(\zeta(3)\) coefficient is
\(-29/6+16/3-7/6=-2/3\). A separate exact SymPy convolution of these
displayed coefficients recovered all four Laurent coefficients of
\(P_3\), including the full polynomial in \(L\). No floating-point
coefficient was accepted in that replay.

## 2. Subgraph and infrared checks

For an initial block of \(j\) loop variables there are \(2j\) hard
denominators, giving superficial ultraviolet degree zero at four
dimensions. A connected hard block starting later in the chain has the
additional propagator from its left boundary. Its degree is \(-2\).
Correlated hard shifts of such a block also retain that boundary
denominator. Consequently the only proper ultraviolet subdivergences
are the initial blocks listed in the note.

These divergent subgraphs form a strictly nested sequence. Decomposing
each forest according to its largest proper subgraph gives
\(B_n+\sum_{j=1}^{n-1}C_jB_{n-j}\), because \(C_j\) already
includes the smaller nested forests. There is no multiplicity for
another subgraph of the same size, and no missing disjoint divergent
block.

For \(p^2>0\), an initial block approaching zero has infrared degree
\(2\) at four dimensions: the propagator to the next fixed momentum is
not singular. Other coincident soft configurations have no worse degree.
Thus the pole extraction in a neighborhood of \(\epsilon=0\) does
not conceal an infrared pole.

## 3. Implementation depth and terminal tensor

The call

```python
bare(loops-inner, high+inner)
```

retains every positive-epsilon term that a pole of order at most
`inner` can consume in a coefficient through `epsilon**high`.
Counterterms are determined recursively from already-prepared lower
orders. The implementation therefore has enough depth for every
coefficient it returns, rather than using only finite lower-loop values.

The same-chain Clifford factors are exactly

\[
\Gamma^{[mn]}\Gamma_{[mn]}=-2\epsilon-4\epsilon^2,
\qquad
\Gamma^{[mnr]}\Gamma_{[mnr]}
=-4\epsilon-12\epsilon^2-8\epsilon^3.
\]

Their independent three-loop finite contractions are

\[
-2\frac23-4\left(-\frac12\right)=\frac23,
\]

\[
-4\frac23-12\left(-\frac12\right)-8\frac16=2.
\]

These are complete Clifford contractions on one chain. No product of
two independent constant-spinor bilinears has been substituted for
either expression. In particular the rank-three answer does not assign
an evanescent continuation to the rank-three state invariant in the
separate two-loop original-field calculation.

The cached public routines now use `lru_cache(typed=True)`, as checked
again in the final source. A boolean therefore cannot alias a cached
integer argument before the routine validates its input. The requested
input-validation correction is resolved; it does not change any derived
coefficient.

## 4. Scope clarification verified

The final note explicitly specifies the graph placement required for
terminal sewing and overall subtraction: the first passive blade belongs to every proper
initial subgraph, while its sewing partner belongs to the full outer
graph outside those proper subgraphs. Then proper counterterms are
open tensors and the overall subtraction is taken on the completed
sewn graph. For that placement the prescribed operation is consistent.

If instead the entire open graph were the object being renormalized
before coupling to an additional external tensor, overall subtraction
would act on that open graph. This is a different operator prescription;
the note's noncommutativity example must not be interpreted as declaring
all such open renormalizations invalid.

Section 3 now states both this placement and the different prescription
in which the entire open graph is first renormalized. The requested
scope clarification is resolved.

The all-loop result is exact for the nested scalar family and the
specified passive tensor placement. It does not enumerate all
supersymmetric gauge-theory graphs, establish a physical Majorana
coefficient, or replace source/partner normalization. After rereading
the corrected note and implementation, I found no outstanding
mathematical or implementation issue in this calculation.
