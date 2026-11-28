# Independent angular and flavour-algebra review of the remaining pairs

This review derives the eight original three-mass-insertion angular
coefficients and checks the source nilpotence identities as universal
ordered-word identities. It does not replace the original graph
census, scalar/auxiliary partner calculation, or current normalization
in [the source calculation](chiral_remaining_pairs.md).

## 1. Three exact angular factors

The original loop slashes obey

\[
\bar{\slashed k}^{\,2}=-\bar k^2,
\qquad
\hat{\slashed k}^{\,2}=-\hat k^2,
\qquad
\bar{\slashed k}\hat{\slashed k}
+\hat{\slashed k}\bar{\slashed k}=0.
\tag{1}
\]

The barred slash reverses the original chirality; the hatted slash
preserves it. For the ordered \(\psi_-^i\psi_+^j\) covariance,
the original charge-conjugation endpoint entry is
\((C_4^{-1})_{-+}=1\). Each antiholomorphic mass vertex has its
original minus sign. Thus the eight three-vertex words have the
following complete angular coefficients. The pole column is the
value at \(\epsilon=0\); the last column is the derivative there.

| First mass vertex | Second mass vertex | Third mass vertex | Exact angular coefficient | Pole | Finite dimensional coefficient |
|---|---|---|---|---:|---:|
| Holomorphic | Holomorphic | Holomorphic | \(\frac{(-2\epsilon)(2-2\epsilon)}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(-1/6\) |
| Holomorphic | Holomorphic | Antiholomorphic | \(\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(1/3\) |
| Holomorphic | Antiholomorphic | Holomorphic | \(\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(1/3\) |
| Antiholomorphic | Holomorphic | Holomorphic | \(\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(1/3\) |
| Holomorphic | Antiholomorphic | Antiholomorphic | \(\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(1/3\) |
| Antiholomorphic | Antiholomorphic | Holomorphic | \(\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(1/3\) |
| Antiholomorphic | Antiholomorphic | Antiholomorphic | \(\frac{8\epsilon}{(4-2\epsilon)(6-2\epsilon)}\) | \(0\) | \(1/3\) |
| Antiholomorphic | Holomorphic | Antiholomorphic | \(\frac{24}{(4-2\epsilon)(6-2\epsilon)}\) | \(1\) | \(5/6\) |

For example, the numerator of the first word is \((\hat k^2)^2\);
that of the last word is \((\bar k^2)^2\). Every other displayed
word has numerator \(-\bar k^2\hat k^2\). Their angular averages
follow directly from the original four barred directions and the
hatted metric trace \(-2\epsilon\):

\[
\begin{aligned}
\left\langle(\bar k^2)^2\right\rangle
&=\frac{24(k^2)^2}{(4-2\epsilon)(6-2\epsilon)},\\
\left\langle\bar k^2\hat k^2\right\rangle
&=\frac{-8\epsilon(k^2)^2}{(4-2\epsilon)(6-2\epsilon)},\\
\left\langle(\hat k^2)^2\right\rangle
&=\frac{(-2\epsilon)(2-2\epsilon)(k^2)^2}
        {(4-2\epsilon)(6-2\epsilon)}.
\end{aligned}
\tag{2}
\]

The brackets here denote only the rotational angular average of
the loop momentum. No field, output spinor or original flavour
index is removed by this integration.

## 2. The pole-carrying word must retain its radial integral

The last row does **not** say that its full ordinary finite
covariance equals \(5/6\). For example, replacing each of four
denominators by the same positive-mass denominator gives

\[
\begin{aligned}
&e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{(k^2)^2}{(k^2+M^2)^4}\\
&\qquad=
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{M^2}\right)^\epsilon
\Gamma(\epsilon)\frac{(3-\epsilon)(2-\epsilon)}6.
\end{aligned}
\tag{3}
\]

The last angular factor times the radial multiplier in (3) is
exactly one:

\[
\frac{24}{(4-2\epsilon)(6-2\epsilon)}
\frac{(3-\epsilon)(2-\epsilon)}6=1.
\tag{4}
\]

The angular finite term and the finite radial multiplier cancel
in this standalone example. Consequently a source-recovery
calculation must combine the ordinary covariance with its actual
scalar/auxiliary partner in a common prescription before assigning
a finite local operation.

The independent original action-breaking calculation in the
source packet has an evanescent angular numerator in every
surviving primitive local family. Its finite coefficient therefore
depends only on the ultraviolet radial residue. A finite radial
change multiplying that evanescent numerator contributes zero in
the \(\epsilon\to0\) limit. This distinction explains why the
raw local Ward result can be checked against the dimensional
coefficients in the table, while the table alone is not a complete
ordinary covariance.

## 3. Universal ordered-flavour identities

The executable constructs each polynomial as an exact dictionary
of ordered original holomorphic-mass, antiholomorphic-mass and
Yukawa insertions. Distinct words are independent. It verifies:

1. The eight angular residues give exactly the fully expanded
   three-factor scalar polynomial in the source note.
2. Replacing each holomorphic mass/background factor in turn by
   its original Yukawa variation, and adding the actual ordered
   scalar classical partner, gives all twelve mixed-fermion
   flavour words.
3. The scalar operation, mixed-fermion operation and that same
   scalar partner satisfy the off-shell nilpotence polynomial
   word by word.
4. Reversing all original matrix orders leaves the ordinary
   Majorana covariance unchanged, as required by the original
   symmetric mass/background tensors.

These are identities in the free associative algebra of the
original factors, so they hold for arbitrary flavour matrices.
No fixed-dimensional flavour example is used as their proof.

```
python stage30/chiral_remaining_pairs_review.py --check
```

[The 23-check certificate](chiral_remaining_pairs_review.json)
contains every exact angular factor and all twelve universal
mixed-fermion words. Its scope is this independent angular and
flavour-algebra review.
