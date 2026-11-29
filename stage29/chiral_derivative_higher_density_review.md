# Independent review of the arbitrary-word matter-source density

## Reviewed conclusion

The new pointwise ordinary **pole-density** identity is valid for every
finite pair of ordered \(D_{+\dot a}\) words. Together with the separately
calculated evanescent breaking, the finite gauge-restoring source, and
the complete ordinary connection/partner insertion, it supports the
pure-\(g^2\), two-antichiral-gaugino coefficient stated in
[chiral_derivative_higher_density.md](chiral_derivative_higher_density.md).

The reviewed source is the gauge-singlet completed matter bilinear

\[
\left(D_{+\dot a_1}\cdots D_{+\dot a_r}\bar\phi_i\right)
\left[D_{+\dot b_1}\cdots D_{+\dot b_s}
(\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right].
\]

The massless original BMHV continuation and elementary restoration of
Stage 28 are retained. Source poles are minimally subtracted, the
explicit finite ordinary-gauge restoring source is included, and
independent homogeneous finite source and partner terms are zero.
Ordinary translations are preserved. This is an output coefficient in
that normalization, not a calculation of every general-theory source
or of the physical Noether charge.

## 1. The all-word numerator bound is sufficient

The original ordinary fermion triangle has two fermion numerators;
the scalar triangle has one fermion numerator and one scalar-vertex
momentum. Each has at most two barred loop factors before inserting
source derivatives. All derivative directions obey

\[
\sigma^\mu_{+\dot a}\sigma_{\mu+\dot b}=0.
\]

After a Feynman shift, every derivative loop factor in an isotropic
Gaussian pairing must therefore pair with one of those original
numerator factors. Three or more derivative loop factors have no
possible nonzero pairing. The complete degree-two generator covers
arbitrary source derivative order. This argument holds before epsilon
expansion and does not require special external momenta.

The degree-two numerator in fact vanishes before multiplication by
the shifted denominator. For the fermion triangle, the three Gaussian
pairings give

\[
\begin{aligned}
\Big[&
(\sigma_{+\dot a}\!\cdot\gamma)\gamma^\mu
(\sigma_{+\dot b}\!\cdot\gamma)
+(\sigma_{+\dot b}\!\cdot\gamma)\gamma^\mu
(\sigma_{+\dot a}\!\cdot\gamma)\\
&+(\sigma_{+\dot a}\!\cdot\sigma_{+\dot b})
\gamma^\nu\gamma^\mu\gamma_\nu
\Big]_{+,\alpha}=0.
\end{aligned}
\]

The same equation holds with the original axial matrix
\(\gamma^\mu\gamma_5\) in the middle. The scalar triangle gives

\[
\Big[
(\sigma_{+\dot a}\!\cdot\sigma_{+\dot b})\gamma^\mu
+\sigma^\mu_{+\dot a}(\sigma_{+\dot b}\!\cdot\gamma)
+\sigma^\mu_{+\dot b}(\sigma_{+\dot a}\!\cdot\gamma)
\Big]_{+,\alpha}=0.
\]

Every equation follows from the exact original row identity
\((\sigma_{+\dot a}\!\cdot\gamma)_{+,\alpha}=0\), retaining all
four values of \(\alpha\). The null slash itself is not the zero
matrix; the reviewer retains this as a negative control.

I additionally replayed the actual original triangles with the entire
shifted denominator replaced by an independent formal variable. Its
coefficient vanishes at each original routing signature before any
barred or hatted momentum polynomial is substituted. This directly
excludes an overlooked hatted part of that denominator; it does not
infer its absence from a restriction to physical external momenta.

## 2. The two parameter cells require only permutations

The reviewer reconstructs the source momenta directly from each
original signed propagator routing. At a simplex vertex the source
antiscalar corners are exactly either

\[
\{0,p,p+q\},\qquad\{0,q,p+q\}.
\]

At every vertex, the full four-vector source momenta add to
\(p+q\). This is checked before taking their \(+\dot a\)
components. The two source factors therefore share one common
exponential after the same parameter permutation. No determinant,
inverse momentum matrix, boundary term, or integration by parts is
used.

The separate full fermion and scalar densities are nonzero. The
independent accumulator reproduces their explicit opposite formulas
on each cell for all 64 colour/output/cell entries. Both directed
colour structures remain separate. Actual external-fermion reversal
exchanges the two spinor entries and all eight momentum indeterminates
and supplies its original minus sign. It is not replaced by a trace
identity for an individual Majorana word.

Because the cancellation holds before differentiating either common
exponential, it proves the ordinary pole identity for every word.
Exceptional and collinear barred momenta are included by the
polynomial identity. The generator calculation is not limited to the
low-degree examples.

## 3. Source restoration and the full partner remain distinct operations

The independent replay also reproduces the nonzero finite hatted
ordinary source density. It has only the transpose-colour entry on
the \(q\) cell and equals the negative of the calculated finite
gauge-restoring source density. Both have the same complete source
exponential. Their cancellation consequently holds for arbitrary
distributed derivatives before the vector variation.

For every original source-connection position,

\[
\sum_\mu\sigma^\mu_{+\dot a}
(\xi^{\mathsf T}C_4\gamma_\mu\Lambda^A)
=-2\bar\lambda^A_{\dot a}.
\]

Thus the antiscalar connection coefficient changes from
\(-\sigma^\mu_{+\dot a}\) to \(+2\bar\lambda_{\dot a}\),
and the matter-fermion connection changes from
\(+\sigma^\mu_{+\dot a}\) to \(-2\bar\lambda_{\dot a}\).
This equality precedes loop integration. The actual ordered
connection-position sum therefore matches the full ordinary partner,
including its nonlocal momentum powers and positive epsilon terms.
The beta moments in the higher-derivative note are consistent with
the original scalar bubble and the extra \((1-x)\) fermion numerator.

The ordinary pointwise densities reviewed here are the UV-pole
generators. They are not asserted to equal the entire finite
nonlocal triangle. The evanescent finite residue, the already
calculated breaking insertion, and the exact ordinary partner are
retained separately in the quantum action principle. This distinction
is necessary for the stated recovered coefficient.

## 4. Remaining source channels and derivative order

The original coupling and field census is unchanged by adding
derivatives. A vector-antifield source candidate uses the original
\(V^\ddagger QV\) vertex with one dynamical gaugino endpoint, so
it attaches to the matter cycle by a bridge and is not a source 1PI
pole. The linear gaugino-antifield vertex has the same bridge issue;
its order-\(g\) two-vector vertex leaves unmatched vector legs with
the one permitted matter Yukawa. Matter-antifield variations leave a
matter factor. Cubic-superpotential contributions cannot reach this
specified matter-free output at the pure-\(g^2\) coefficient.

A hatted-vector source tensor is sewn to its original vector
variation. That variation supplies a separate rank-one commuting-state
bilinear, whose exact transpose rule makes it zero. In a barred-vector
triangle, the original fermion numerators have at most two hatted
Clifford factors regardless of derivative order. Their rank-one and
rank-two terminal bilinears vanish. Two external hatted numerator
momenta leave no barred loop numerator to pair with the holomorphic
derivative loops and cannot supply a triangle UV pole. The remaining
possible shifted-denominator hatted term has the degree-two generator
coefficient proved zero in Section 1.

These arguments justify the all-word extension of the exclusions in
this source/output/coupling block. They do not eliminate independent
finite homogeneous source choices in a different normalization.

## 5. Independent certificate and conclusion

[chiral_derivative_higher_density_review.py](chiral_derivative_higher_density_review.py)
performs 391 exact checks. In addition to the full original replay,
it verifies the 12 original corner maps and independently integrates
100 derivative-allocation polynomials through \(r,s\leq3\).
Every coefficient agrees with the finite factorial sum in the result.
The coefficient formula itself follows for all orders by the binomial
theorem and the exact simplex monomial integral.

No unresolved defect was found in the reviewed arbitrary-word
pure-\(g^2\) two-antichiral-gaugino coefficient. All derivative
orders follow from the numerator bound and pointwise density
identity; the finite checks verify their implementation and
normalization. Other outputs, higher coupling monomials, physical
Noether matching, and \(Q_2,Q_3\) remain outside this conclusion.

```bash
python stage29/chiral_derivative_higher_density_review.py --check
```
