# What the left regular Clifford module does and does not establish

The left regular module gives an exact realization of the proposed
scalar word functional. It does **not**, by itself, supply the same
normalization for a closed spinor trace and an original rank-one source
insertion. This construction is therefore not adopted as a new
all-loop source prescription.

## 1. The word-functional construction is valid

For an integer number of hatted directions, use all ordered exterior
blades as an orthonormal basis of the Clifford algebra with
\((\Gamma^m)^2=-1\). Left multiplication by \(\Gamma^m\) toggles
the membership of \(m\) in a basis blade. Its sign is minus one to
the power

\[
\text{number of blade indices smaller than }m
+\begin{cases}1,&m\text{ is already in the blade},\\0,&m\text{ is absent}.
\end{cases}
\]

These are real signed-permutation matrices. They obey the complete
Clifford relations and are skew under transpose, so the identity is
a valid symmetric hatted charge matrix. Together with the original
four-component charge matrix, this has the required Majorana
transpose properties.

Take the common commuting constant spinor to be the unit scalar blade.
For every Clifford word,

\[
s_0^T\Gamma^{m_1}\cdots\Gamma^{m_r}s_0
=\text{scalar part of }\Gamma^{m_1}\cdots\Gamma^{m_r}
=2^{-n}\operatorname{Tr}_{\rm regular}
 (\Gamma^{m_1}\cdots\Gamma^{m_r}),
\tag{1}
\]

where this paragraph's integer \(n\) is the number of hatted
directions. The regular module has dimension \(2^n\).
For a nonempty exterior blade the left action changes every basis
label by the same nonempty symmetric difference; its matrix trace
and its scalar-state matrix element are both zero. The empty blade
has matrix trace \(2^n\) and scalar-state matrix element one.
This proves (1) for all words by linearity.

Thus every nonempty antisymmetric state bilinear is exactly zero in
this particular reducible module. That is additional state data;
it does not follow from the original unit scalar pairing alone.

## 2. Rank-one source sewing has a different normalization

Consider the actual rank-one source tensor \(s_0s_0^T\). Its two
relevant evaluations are

\[
\operatorname{Tr}_{\rm regular}(s_0s_0^T)
=s_0^Ts_0=1,
\qquad
2^{-n}\operatorname{Tr}_{\rm regular}(s_0s_0^T)=2^{-n}.
\tag{2}
\]

The second value disagrees with the original open source normalization
for every positive integer \(n\). The rank-one matrix is not a left
Clifford multiplication operator: if it were left multiplication by
an algebra element, applying it to the unit would force that element
to be the unit, but the rank-one matrix is not the identity.

The obstruction is also visible without selecting a trace formula.
For the ordered exterior blades, all matrices
\(\Gamma^{i_1}\cdots\Gamma^{i_r}\) are orthogonal and

\[
\sum_{\text{all exterior blades}}
\Gamma^{i_1}\cdots\Gamma^{i_r}\,
s_0s_0^T\,
(\Gamma^{i_1}\cdots\Gamma^{i_r})^T
=1_{\rm regular}.
\tag{3}
\]

Each summand is the rank-one projector onto one distinct basis blade.
A single linear cyclic trace assigning every such conjugate source
tensor its original open value one must assign the identity the value
\(2^n\). It cannot simultaneously assign the identity the normalized
closed value one.

Equation (1) therefore cannot be extended to the algebra containing
the original rank-one source insertions by silently using the same
normalized finite-matrix trace. Prescribing one weight for a closed
bulk cycle and another for a marked source path would be additional
source/contact data, requiring its own consistency proof.

A uniform scalar rescaling of the source does not fix the problem.
The unit pairing gives \((s_0s_0^T)^2=s_0s_0^T\). Multiplying that
source tensor by a scalar \(a\), the two normalized traces are

\[
2^{-n}\operatorname{Tr}_{\rm regular}(a s_0s_0^T)=a\,2^{-n},
\qquad
2^{-n}\operatorname{Tr}_{\rm regular}[(a s_0s_0^T)^2]=a^2\,2^{-n}.
\tag{3a}
\]

Restoring the original one-source value one forces \(a=2^n\).
The two-source sewn value is then \(2^n\), so it is not restored
for any positive integer \(n\). This excludes a single scalar fix;
it does not exclude a more extensive, separately proved contact
normalization.

## 3. Literal field multiplicity versus the formal BMHV trace

A Grassmann field literally valued in this finite regular module has
the unnormalized closed fermion trace. It supplies a factor \(2^n\)
per closed hatted spinor cycle. Multiplying its kinetic action and
interaction vertices by a common scalar does not remove that factor:
the vertex factors cancel the inverse factors from the propagators
around the cycle. The original Majorana factor remains separate.

The repository's formal BMHV convention instead normalizes the hatted
closed trace of the identity to one. Changing between these two rules
is not immaterial in a divergent graph; for example,

\[
\lim_{\epsilon\to0}
\frac{2^{-2\epsilon}-1}{\epsilon}=-2\log2.
\tag{4}
\]

The valid regular-state construction on bare words consequently does
not yet remove the all-loop source-normalization problem. A different
formal completion, an explicit source normalization or a consistent
replica prescription might be investigated, but none is supplied by
(1) alone and none is adopted here. This is not an impossibility
claim about every formal BMHV completion.

The certificate verifies the construction in every integer hatted
dimension from zero through eight, every basis blade, all generator
relations, the complete projector sum, and the normalization mismatch.
Its general proof is (1)–(3), not an interpolation of those finite
checks. It assigns no dimensional continuation or physical graph
coefficient.

```bash
python stage28/chiral_regular_module.py --check
```
