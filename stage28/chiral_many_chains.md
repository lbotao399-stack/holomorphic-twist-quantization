# Complete terminal contraction of arbitrarily many hatted fermion chains

[chiral_many_chains.py](chiral_many_chains.py) extends the terminal
two-chain calculation to any finite number of distinct original fermion
paths. It retains their common commuting hatted spinor, symmetric charge
matrix, and original scalar normalization. It does not replace an open
spinor chain by a matrix trace, supply a dimensional continuation, or
alter the completed physical graph calculations.

The output consists of explicit powers of \(d-4\) and fully contracted
products of the original antisymmetric state bilinears. Every connected
contraction pattern is retained as a separate symbolic tensor unless
ordinary antisymmetry proves it zero. This is a conservative, potentially
redundant presentation; algebraic independence of these symbols is not
asserted and no additional Fierz quotient is imposed.

## 1. Original convention and terminal domain

The original hatted Clifford and state identities are

\[
\Gamma^m\Gamma^n+\Gamma^n\Gamma^m=-2\delta^{mn},
\qquad
\hat C^T=\hat C,
\qquad
s_0^T\hat C s_0=1.
\]

All indices in the input must be completely paired. A dummy label occurs
exactly twice across the gamma words and any explicitly supplied metric
edges. Occurrences in the same word are allowed. Free indices, fourfold
occurrences of one dummy, and incomplete metric pairings are rejected.
No bound on the word length, blade rank, or number of chains is imposed.

Each original word is expanded by
[recovery_clifford.py](recovery_clifford.py) into its complete sum of
metric contractions and antisymmetric gamma words. Antisymmetrization
has weight \(1/r!\). The original transpose identity gives

\[
\bigl(\hat C\Gamma^{[m_1}\cdots\Gamma^{m_r]}\bigr)^T
=(-1)^{r(r+1)/2}
\hat C\Gamma^{[m_1}\cdots\Gamma^{m_r]}.
\]

The commuting-state bilinear therefore vanishes for ranks
\(1,2,5,6,9,10,\ldots\). Every other rank is retained. Rank zero is
the prescribed scalar pairing one. This rule is applied to complete
antisymmetric terms, not to a raw gamma word or an open subgraph.

## 2. Metric contraction and signed graph canonicalization

The algorithm joins all metric edges before treating any remaining state
tensor. In every expanded term, each original dummy still has total
incidence two, counting its metric ends and blade slots. Consequently,
every connected metric component is either a cycle without blade ends
or a path with exactly two blade ends.

Each closed component contributes one factor \(d-4\). If both ends of a
path lie on the same antisymmetric blade, that blade has repeated indices
and the term is zero. Otherwise the path gives one edge between two
distinct blade vertices. The vertex degree is exactly the blade rank.
No closed metric factor is absorbed into an unspecified state tensor.

For each connected resulting graph, the implementation performs the
following finite operations:

1. Order vertex rank classes and enumerate every permutation within each
   class. This accounts for commuting copies of the same original state
   bilinear, while leaving all physical external spinor and colour
   positions untouched.
2. Record the multiplicity of each pair of vertices. Choose the least
   complete multiplicity list as the canonical graph.
3. Order the graph edges and calculate the exact slot-permutation sign
   at every blade. Multiply these signs. A permutation of parallel edges
   changes the signs at both endpoints and therefore gives net sign one.
4. If two canonical labelings have opposite signs, the contraction equals
   its own negative and is zero. Otherwise keep the signed canonical
   graph as an explicit state tensor.

Disconnected components factor exactly because their dummy sums are
independent. A connected graph with two vertices and \(r\) edges is
identified, without a factorial change, with the existing ordered
contraction

\[
\sum_{m_1,\ldots,m_r}
\bigl(s_0^T\hat C\Gamma^{[m_1}\cdots\Gamma^{m_r]}s_0\bigr)^2.
\]

Thus the new algorithm agrees with
[recovery_two_chains.py](recovery_two_chains.py), including its
normalization. For example, two disconnected rank-three pairs give the
square of that ordered rank-three contraction; a connected four-vertex
graph is not replaced by the square.

These steps prove the algorithm for every finite input: word expansion,
metric union, connected-component decomposition and vertex enumeration
all terminate. The finite matrix tests below verify the implementation
separately from this argument. Canonicalization can be expensive for
many equal-rank vertices, but it introduces no truncation or maximum rank.

## 3. Connected three-chain and four-chain tensors

Every repeated hatted index in the following formulas is summed. The
full three-chain word gives the exact identity

\[
\begin{aligned}
&\sum_{m,n,r,s,t}
(s_0^T\hat C\Gamma^m\Gamma^n\Gamma^r s_0)
(s_0^T\hat C\Gamma^m\Gamma^s\Gamma^t s_0)
(s_0^T\hat C\Gamma^n\Gamma^r\Gamma^s\Gamma^t s_0)
\\
&=\sum_{m,n,r,s,t}
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^{r]}s_0)
(s_0^T\hat C\Gamma^{[m}\Gamma^s\Gamma^{t]}s_0)
(s_0^T\hat C\Gamma^{[n}\Gamma^r\Gamma^s\Gamma^{t]}s_0)
\\
&\quad-2\sum_{m,n,r}
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^{r]}s_0)^2.
\end{aligned}
\tag{1}
\]

The first term on the right is a connected contraction of ranks
\((3,3,4)\), with one, two and two edges between its vertex pairs.
The two scalar pieces of the last raw four-gamma word produce the
displayed coefficient \(-2\); they are not deleted.

The four-chain tetrahedral contraction is also kept in full:

\[
\begin{aligned}
\sum_{m,n,r,s,t,u}
&(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^{r]}s_0)
(s_0^T\hat C\Gamma^{[m}\Gamma^s\Gamma^{t]}s_0)
\\[-2pt]
&\times(s_0^T\hat C\Gamma^{[n}\Gamma^s\Gamma^{u]}s_0)
(s_0^T\hat C\Gamma^{[r}\Gamma^t\Gamma^{u]}s_0).
\end{aligned}
\tag{2}
\]

Its graph has one edge between every pair of four vertices. It differs
from both a disconnected product of rank-three squares and the connected
graph with edge multiplicities \((0,1,2,2,1,0)\).

The full three-rank-four calculation retains another exact metric term:

\[
\begin{aligned}
&\sum_{m,n,r,s,t,u}
(s_0^T\hat C\Gamma^m\Gamma^n\Gamma^r\Gamma^s s_0)
(s_0^T\hat C\Gamma^m\Gamma^n\Gamma^t\Gamma^u s_0)
(s_0^T\hat C\Gamma^r\Gamma^s\Gamma^t\Gamma^u s_0)
\\
&=\sum_{m,n,r,s,t,u}
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^r\Gamma^{s]}s_0)
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^t\Gamma^{u]}s_0)
(s_0^T\hat C\Gamma^{[r}\Gamma^s\Gamma^t\Gamma^{u]}s_0)
\\
&\quad-6\sum_{m,n,r,s}
(s_0^T\hat C\Gamma^{[m}\Gamma^n\Gamma^r\Gamma^{s]}s_0)^2
 +(d-4)^3-4(d-4)^2+4(d-4).
\end{aligned}
\tag{3}
\]

For a separate exact zero, consider six rank-three vertices in the
complete bipartite graph with three vertices in each part. Swapping two
vertices in the first part exchanges commuting factors. At each of the
three vertices in the other part it exchanges two antisymmetric slots.
The total sign is \((-1)^3=-1\), so this contraction is zero. The
implementation detects that graph automorphism without a matrix trace
or a finite-dimensional Fierz identity.

## 4. Independent matrix verification

The independent comparator uses the complete real sixteen-dimensional
\(\mathrm{Cl}(0,8)\) matrices from
[chiral_hat_state.md](chiral_hat_state.md). Each raw gamma word is
multiplied as a signed permutation matrix before contracting its actual
constant-spinor endpoints. The comparator does not use the formal graph
reduction. Integer tensor contractions have an explicit overflow bound:
with \(k\) summed indices and \(q\) chains, the absolute sum is at most
\(8^k(s_0^Ts_0)^q\) before dividing by the state normalization.

The certificate contains **8,394 exact checks**:

| Check | Count |
|---|---:|
| Every complete pairing through six gamma letters, every weak division into one through four chains, three exact normalized states | 5,976 |
| Agreement with the frozen two-chain routine on the complete corresponding pairing census | 124 |
| Every local blade permutation and every vertex permutation of the connected three-chain and tetrahedral four-chain examples | 2,190 |
| Five connected three-, four- and six-chain examples, four states, raw and antisymmetric matrices separately | 40 |
| Explicit metric networks, four states | 12 |
| All-rank pair normalization through rank sixteen, graph/loop identities and continuation rejection controls | 52 |

The first row contains 1,992 distinct paired-word/cut patterns; dummy
renamings describe the same complete Einstein contraction. Empty chains
are included. The explicit connected examples are evaluated in four
different states, including a rationally normalized nonchiral state.

For the first unit state of that exact matrix representation, the
ordered rank-three square is \(42\). The connected values are

| Complete state contraction | Exact value in that matrix example |
|---|---:|
| Ranks \((3,3,4)\), first term on the right of (1) | \(-168\) |
| Tetrahedral four-chain contraction (2) | \(-126\) |
| Connected four-chain double cycle | \(252\) |
| Three-rank-four connected term in (3) | \(-336\) |
| Two disconnected rank-three pairs | \(42^2=1764\) |
| Six-chain complete bipartite contraction | \(0\) |

These are matrix checks at integer hatted dimension eight. They are not
assigned to the dimensionally continued physical state. In particular,
neither \(-126\) nor \(1764\) is substituted for a graph invariant in
dimensional regularization.

## 5. Missing continuation is an explicit error

The Laurent helper requires explicit data for every surviving connected
state tensor. Substitution is simultaneous. It then checks the complete
result again, rejecting every remaining state symbol, including a
three- or four-chain symbol introduced by another supplied continuation.
An unresolved coefficient, an undefined function even when evaluated at
zero, an unexpanded function, or an unspecified series remainder is also
rejected. Every Laurent coefficient must be an exact finite numerical
expression; floating-point values, not-a-number values and all infinities
are rejected explicitly.

The helper accepts explicit Laurent polynomials. Such input is declared
continuation data, not an estimate or an interpolation; the caller must
supply all coefficients required by the accompanying pole. The finite
polynomial control

\[
\frac{\epsilon-2\epsilon^2}{\epsilon^2}
=\frac1\epsilon-2
\]

checks that the supplied positive-epsilon coefficient survives exactly.
It does not assign that continuation to any physical state tensor.

Open proper subgraphs still use the complete open Clifford engine. The
new terminal calculation is applied only after all remaining lines,
ordinary source poles, partner terms and local counterterm insertions
have been sewn. The physical all-loop recovery still requires the
actual original graph coefficients and either cancellation of every
unfixed state tensor or a justified continuation with compatible
source/contact normalization. The failed regular-module proposal in
[chiral_regular_module.md](chiral_regular_module.md) is not adopted.

```bash
python stage28/chiral_many_chains.py --check
```
