# Retaining all hatted ranks across two fermion chains

[recovery_two_chains.py](recovery_two_chains.py) extends the exact open
Clifford calculation to the terminal contraction of two distinct
fermion chains. It uses the original symmetric hatted charge matrix,
the same commuting constant hatted spinor on each external endpoint,
and only the scalar normalization
\(s_0^T\hat C s_0=1\).

The algorithm keeps the full antisymmetric Clifford expansion of each
word. It joins all metric contractions before comparing the two
remaining antisymmetric words. Repeated indices inside either word
give zero. Equal-rank words with all indices contracted across the
two chains retain their complete constant-spinor bilinear product.
Their relative permutation sign is retained. Remaining closed metric
components give their explicit powers of \(d-4\).

The transpose identity is

\[
\left(\hat C\Gamma^{[m_1}\cdots\Gamma^{m_r]}\right)^T
=(-1)^{r(r+1)/2}
\hat C\Gamma^{[m_1}\cdots\Gamma^{m_r]}.
\]

Thus the commuting-state bilinears of ranks
\(1,2,5,6,9,10,\ldots\) vanish. Ranks
\(3,4,7,8,\ldots\) remain independent continuation data.
This is an all-rank rule; it is not inferred by interpolation in an
integer dimension.

## Exact terminal identities

Every repeated hatted index below is summed, and antisymmetrization
has weight \(1/r!\). The complete, unreduced products satisfy

\[
\sum_{m,n}
(s_0^T\hat C\Gamma^m\Gamma^n s_0)
(s_0^T\hat C\Gamma^m\Gamma^n s_0)=d-4,
\]

\[
\sum_{m,n,r}
(s_0^T\hat C\Gamma^m\Gamma^n\Gamma^r s_0)^2
=
\sum_{m,n,r}
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^{r]}s_0)^2,
\]

\[
\begin{aligned}
&\sum_{m,n,r,s}
(s_0^T\hat C\Gamma^m\Gamma^n\Gamma^r\Gamma^s s_0)^2
\\
&\quad=3(d-4)^2-2(d-4)
+\sum_{m,n,r,s}
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^r\Gamma^{s]}s_0)^2.
\end{aligned}
\]

The last two independent terms cannot be replaced by the scalar of
the **matrix product** of the two words: the two external spinor
pairings remain distinct. For example,

\[
\sum_{m,n}
(s_0^T\hat C\Gamma^{[m}\Gamma^{n]}s_0)^2=0,
\]

whereas sewing those matrices along one spinor line gives

\[
\sum_{m,n}s_0^T\hat C
\Gamma^{[m}\Gamma^{n]}\Gamma_{[m}\Gamma_{n]}s_0
=(d-4)-(d-4)^2.
\]

These different contractions are represented by different routines.

## Independent verification

The certificate checks every paired-index word through six letters
and every division of that word into two fermion chains: 664 cases.
It also checks all 24 relative orderings of two rank-four words.
Each is compared with the full original-sign real sixteen-dimensional
Clifford matrices in hatted dimension eight, using three different
commuting spinors. The matrix comparator uses integer signed
permutations, so it does not reuse the formal contraction algorithm.

The 2,064 matrix comparisons and fourteen algebraic checks all pass.
The rank-three contracted values for the three equally normalized
states are exactly \(42,0,0\). The independent full quartic identity
in [chiral_hat_state.md](chiral_hat_state.md) explains this difference.
No dimensional continuation is inferred from these integer-dimensional
checks.

## Use inside the recovery calculation

Open subgraphs still use
[recovery_clifford.py](recovery_clifford.py): every open hatted index
and Clifford rank remains available for sewing to the remaining graph.
The new two-chain routine is terminal. It rejects a label that is not
completely paired. Its Laurent helper also rejects an unspecified
surviving constant-state invariant, including one introduced inside
another supplied state's continuation. This prevents a missing
evanescent normalization from silently being treated as zero.

One must either prove that the coefficients of the independent
state invariants cancel, or supply their continuation and the
corresponding evanescent source mixing. For the leading
\(f f\bar\lambda\) graph sum, the independent
[full branch certificate](two_loop_mixed_hat_certificate.md) proves
the required cancellation before integration. That special theorem
does not establish a general per-chain trace rule.

Finite effects from evanescent operator definitions are a separate
renormalization issue, also treated in
[Dugan and Grinstein, Physics Letters B 256 (1991) 239–244](https://doi.org/10.1016/0370-2693(91)90680-O)
and
[Herrlich and Nierste, Nuclear Physics B 455 (1995) 39–58](https://arxiv.org/abs/hep-ph/9412375).
Neither reference supplies the graph coefficients required by this
repository's source Ward recursion.

```bash
python stage28/recovery_two_chains.py --check
```
