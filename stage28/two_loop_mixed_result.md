# Complete leading two-loop mixed-source coefficient

The leading two-loop coefficient of the original completed source

\[
 f^A f^B\bar\lambda^E_{\dot a}
 \longrightarrow \Lambda^C(p)\Lambda^D(v)
\]

has been calculated at coupling degree \(g^3\), for both source dotted
indices and every original output spinor index. The result is an
identity for arbitrary physical momenta. It retains all original
equation-of-motion tensors and all unreduced colour factors.

The [mixed source and partner theorem](chiral_mixed_source_matching.md),
the [bulk counterterm calculation](two_loop_mixed_bulk_counterterms.md),
and their [independent review](two_loop_mixed_matching_review.md)
identify the complete prepared result, after overall minimal subtraction,
with this antifield-degree-zero field-output coefficient of
\(s_2(f^A f^B\bar\lambda^E_{\dot a})\). The finite bulk prescription is the
[canonical normal form](finite_normalization.md)
\(b_{\rm fin}(0)=r_{V,{\rm fin}}(0)=0\): these are respectively the finite
gaugino kinetic and gauge-antifield supersymmetry-vertex coefficients.
Independent finite source and coloured-partner counterterms are zero.

This result concerns the displayed original source and its complete
two-gaugino output at \(g^3\). Other source words, extra covariant
derivatives, higher coupling orders, antifield outputs, and the joint
normalization of the full two-loop Noether charge require additional
calculations.

## 1. Complete spinor tensor

The external momentum \(p\) belongs to the first original gaugino of
colour \(C\), and \(v\) to the second of colour \(D\).
Spinor raising uses the original epsilon convention.
The eight column numbers below designate the following full spinor
expressions; no equation of motion has been imposed.

| Column | Full original spinor expression |
| ---: | --- |
| 1 | \(p_{+\dot a}(\epsilon^{\dot b\dot c}p_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}p_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 2 | \(p_{+\dot a}(\epsilon^{\dot b\dot c}p_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}v_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 3 | \(p_{+\dot a}(\epsilon^{\dot b\dot c}v_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}p_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 4 | \(p_{+\dot a}(\epsilon^{\dot b\dot c}v_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}v_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 5 | \(v_{+\dot a}(\epsilon^{\dot b\dot c}p_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}p_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 6 | \(v_{+\dot a}(\epsilon^{\dot b\dot c}p_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}v_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 7 | \(v_{+\dot a}(\epsilon^{\dot b\dot c}v_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}p_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |
| 8 | \(v_{+\dot a}(\epsilon^{\dot b\dot c}v_{+\dot b}\bar\lambda^C_{\dot c}(p))(\epsilon^{\dot d\dot e}v_{+\dot d}\bar\lambda^D_{\dot e}(v))\) |

The coefficients are **ordered amputated two-gaugino kernels**. For
each table cell, multiply the displayed rational number by its full
spinor column and original colour factor, then sum every cell.
The common finite-kernel factor is

\[
 \frac{i g^3}{(16\pi^2)^2}.
\]

When reconstructing the local source density with both output colour
labels, spinor indices and momenta summed or integrated, multiply the
ordered kernel by \(1/2\), the usual identical-fermion factor. This is
the same ordered-kernel convention as in the original one-loop
[full derivative theorem](derivative_theorem.md).

### Finite coefficient after overall minimal subtraction

| Original colour factor | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(\sum_{x,y}F_{ACx}F_{BDy}F_{Exy}\) | \(-7/432\) | \(3/32\) | \(-1/36\) | \(-11/864\) | \(-11/864\) | \(3/32\) | \(-1/36\) | \(-7/432\) |
| \(\sum_{x,y}F_{ACx}F_{Bxy}F_{DEy}\) | \(1/864\) | \(-3/64\) | \(1/72\) | \(-1/48\) | \(95/1728\) | \(-43/432\) | \(1/24\) | \(-11/288\) |
| \(\sum_{x,y}F_{ADx}F_{BCy}F_{Exy}\) | \(7/432\) | \(-3/32\) | \(1/36\) | \(11/864\) | \(11/864\) | \(-3/32\) | \(1/36\) | \(7/432\) |
| \(\sum_{x,y}F_{ADx}F_{Bxy}F_{CEy}\) | \(11/288\) | \(43/432\) | \(-1/24\) | \(-95/1728\) | \(1/48\) | \(3/64\) | \(-1/72\) | \(-1/864\) |
| \(\sum_{x,y}F_{Axy}F_{BCx}F_{DEy}\) | \(1/864\) | \(-3/64\) | \(1/72\) | \(-1/48\) | \(95/1728\) | \(-43/432\) | \(1/24\) | \(-11/288\) |
| \(\sum_{x,y}F_{Axy}F_{BDx}F_{CEy}\) | \(11/288\) | \(43/432\) | \(-1/24\) | \(-95/1728\) | \(1/48\) | \(3/64\) | \(-1/72\) | \(-1/864\) |

The dummy indices \(x,y\) are summed independently in every row. The
six literal colour tensors are retained individually. Their coefficient
vectors have relations, visible directly in the table, but no Jacobi
identity, colour trace, representation-rank identity or source-colour
identification was used.

The two-undotted and mixed-chirality output tensors are exactly zero
for all momenta, by the separate original-graph proof in Section 3.
In particular, their zeros are not inferred by fitting only the barred
entries.

### Complete prepared pole

The regulator is the same \(\epsilon\) used by the exact BMHV engine.
The ten pole rows below multiply the same eight spinor columns and

\[
 \frac{i g^3}{\epsilon(16\pi^2)^2}.
\]

| Original colour factor | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(\sum_{x,y}F_{ACE}F_{Bxy}F_{Dxy}\) | \(0\) | \(-1/6\) | \(0\) | \(0\) | \(0\) | \(0\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{ACx}F_{BDy}F_{Exy}\) | \(1/36\) | \(0\) | \(0\) | \(1/36\) | \(1/36\) | \(0\) | \(0\) | \(1/36\) |
| \(\sum_{x,y}F_{ACx}F_{Bxy}F_{DEy}\) | \(-1/72\) | \(0\) | \(0\) | \(0\) | \(-1/72\) | \(1/9\) | \(0\) | \(1/24\) |
| \(\sum_{x,y}F_{ADE}F_{Bxy}F_{Cxy}\) | \(0\) | \(0\) | \(0\) | \(0\) | \(0\) | \(1/6\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{ADx}F_{BCy}F_{Exy}\) | \(-1/36\) | \(0\) | \(0\) | \(-1/36\) | \(-1/36\) | \(0\) | \(0\) | \(-1/36\) |
| \(\sum_{x,y}F_{ADx}F_{Bxy}F_{CEy}\) | \(-1/24\) | \(-1/9\) | \(0\) | \(1/72\) | \(0\) | \(0\) | \(0\) | \(1/72\) |
| \(\sum_{x,y}F_{Axy}F_{BCE}F_{Dxy}\) | \(0\) | \(-1/6\) | \(0\) | \(0\) | \(0\) | \(0\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{Axy}F_{BCx}F_{DEy}\) | \(-1/72\) | \(0\) | \(0\) | \(0\) | \(-1/72\) | \(1/9\) | \(0\) | \(1/24\) |
| \(\sum_{x,y}F_{Axy}F_{BDE}F_{Cxy}\) | \(0\) | \(0\) | \(0\) | \(0\) | \(0\) | \(1/6\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{Axy}F_{BDx}F_{CEy}\) | \(-1/24\) | \(-1/9\) | \(0\) | \(1/72\) | \(0\) | \(0\) | \(0\) | \(1/72\) |

Overall minimal subtraction removes exactly these negative-epsilon
coefficients. It introduces no additional finite source term in the
declared prescription. All higher poles, all auxiliary-mass logarithms
and all zeta coefficients cancel in the complete prepared sum.

### Nonzero original action-breaking contribution

The source is odd. With the source placed first, its original
double insertion carries \(-\Delta_0\), while the evanescent source
has the two positive terms

\[
 E_{f^A}f^B\bar\lambda^E_{\dot a}
 +f^A E_{f^B}\bar\lambda^E_{\dot a}.
\]

The action-breaking family is nonzero and was retained throughout.
Its finite contribution, including that source-first sign and the same
common factor \(i g^3/(16\pi^2)^2\), is

| Original colour factor | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(\sum_{x,y}F_{ACx}F_{BDy}F_{Exy}\) | \(7/1728\) | \(23/864\) | \(1/288\) | \(1/96\) | \(1/96\) | \(23/864\) | \(1/288\) | \(7/1728\) |
| \(\sum_{x,y}F_{ACx}F_{Bxy}F_{DEy}\) | \(0\) | \(19/864\) | \(0\) | \(1/96\) | \(-19/864\) | \(0\) | \(-1/96\) | \(0\) |
| \(\sum_{x,y}F_{ADx}F_{BCy}F_{Exy}\) | \(-7/1728\) | \(-23/864\) | \(-1/288\) | \(-1/96\) | \(-1/96\) | \(-23/864\) | \(-1/288\) | \(-7/1728\) |
| \(\sum_{x,y}F_{ADx}F_{Bxy}F_{CEy}\) | \(0\) | \(0\) | \(1/96\) | \(19/864\) | \(-1/96\) | \(-19/864\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{Axy}F_{BCx}F_{DEy}\) | \(0\) | \(19/864\) | \(0\) | \(1/96\) | \(-19/864\) | \(0\) | \(-1/96\) | \(0\) |
| \(\sum_{x,y}F_{Axy}F_{BDx}F_{CEy}\) | \(0\) | \(0\) | \(1/96\) | \(19/864\) | \(-1/96\) | \(-19/864\) | \(0\) | \(0\) |

The complete simple poles of the action-breaking family are

| Original colour factor | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(\sum_{x,y}F_{ACx}F_{BDy}F_{Exy}\) | \(-1/144\) | \(-1/36\) | \(0\) | \(0\) | \(0\) | \(-1/36\) | \(0\) | \(-1/144\) |
| \(\sum_{x,y}F_{ACx}F_{Bxy}F_{DEy}\) | \(0\) | \(-1/72\) | \(0\) | \(0\) | \(1/72\) | \(0\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{ADx}F_{BCy}F_{Exy}\) | \(1/144\) | \(1/36\) | \(0\) | \(0\) | \(0\) | \(1/36\) | \(0\) | \(1/144\) |
| \(\sum_{x,y}F_{ADx}F_{Bxy}F_{CEy}\) | \(0\) | \(0\) | \(0\) | \(-1/72\) | \(0\) | \(1/72\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{Axy}F_{BCx}F_{DEy}\) | \(0\) | \(-1/72\) | \(0\) | \(0\) | \(1/72\) | \(0\) | \(0\) | \(0\) |
| \(\sum_{x,y}F_{Axy}F_{BDx}F_{CEy}\) | \(0\) | \(0\) | \(0\) | \(-1/72\) | \(0\) | \(1/72\) | \(0\) | \(0\) |

with common factor \(i g^3/[\epsilon(16\pi^2)^2]\).
The independent evanescent-source family, action-breaking family and
their sum are separately recorded, with every original tensor entry,
in [two_loop_mixed_coefficients.json](two_loop_mixed_coefficients.json)
and the complete [raw audit](two_loop_mixed_all.json.gz).

## 2. A nonzero value after actual Lie-algebra identities

For \(F_{abc}=\epsilon_{abc}\), \(\epsilon_{012}=1\), set

\[
 (A,B,E,C,D)=(0,0,0,1,2),\qquad
 p=(1,0,0,0),\qquad v=(1,0,2,0).
\]

Summing every internal colour index over \(0,1,2\) gives the following
finite ordered-kernel entry for source index \(\dot a=\dot+\) and both
output gaugino indices \(\dot+\):

\[
 \frac{5g^3}{24(16\pi^2)^2}.
\]

Thus the finite tensor does not vanish after the actual antisymmetry
and Jacobi relations of this Lie algebra. The primary coefficient
file records the complete thirty-two-entry tensor for this colour
assignment. The
[independent reconstruction](two_loop_mixed_reconstruction_review.md)
computes all thirty-two entries directly from the raw matrices with
integer epsilon contractions and verifies the same \(5/24\).
The full unreduced colour answer above remains the primary result.

## 3. Why the tensor reconstruction is complete

The selected supercharge component fixes left weight \(3/2\).
It does not imply that only left spin \(3/2\) occurs: the original
source has spin \((2,1/2)\), so left spin \(5/2\) must also be included.
The [complete Lorentz certificate](two_loop_mixed_basis.md) gives
twenty covariants, with multiplicities

| Output spinors and left spin | Momentum degree \((0,3)\) | \((1,2)\) | \((2,1)\) | \((3,0)\) | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Barred, barred; \(3/2\) | 1 | 3 | 3 | 1 | 8 |
| Undotted, undotted; \(3/2\) | 1 | 4 | 4 | 1 | 10 |
| Undotted, undotted; \(5/2\) | 0 | 1 | 1 | 0 | 2 |
| Either mixed chirality | 0 | 0 | 0 | 0 | 0 |

This completeness statement uses the full rotation characters and
direct raising/weight identities. It uses no R-current Ward identity.
A general twenty-coefficient tensor needs two independent momentum
fixtures: one fixture has ranks \(2,7,7,2\), whereas two have ranks
\(2,8,8,2\).

For the computed graph family, all twelve undotted coefficients are
independently proved zero for every momentum. The proof has two parts.

First, the
[complete hatted-spinor certificate](two_loop_mixed_hat_certificate.md)
keeps both open fermion paths. A commuting constant-spinor scalar
normalization does not imply vanishing rank-three bilinears. Instead,
the complete leading-order graph census has at most six hatted
Clifford letters; its only possible additional scalar invariant pairs
two antisymmetric rank-three words. All eight candidate branches per
source dot have adjacent original source and propagator factors with
the same hatted momentum. Their full product is

\[
 \widehat{\slashed k}\,\widehat{\slashed k}
 =-\widehat k^2\mathbf1.
\]

Their rank-three coefficient is therefore zero before Taylor expansion
or pole extraction. Rank-one and rank-two constant-state bilinears
vanish by transpose. After the complete hatted integration, an unmatched
higher antisymmetric word has two of its own indices contracted by a
metric and vanishes. The argument applies to full open words across
proper-source forest boundaries; it does not replace each unresolved
inner chain by an independent trace.

Second, the [original-path chirality certificate](two_loop_mixed_chirality.py)
multiplies the full matrix chirality identities along each fermion
path. A surviving constant-to-external path forces a barred external
gaugino. A constant-to-constant path has inconsistent endpoint
chirality and is zero, including its external-to-external companion.
It follows that both original outputs are barred for all momenta.
The mixed source and bulk matching proofs preserve these same zero
blocks.

Only after this global theorem is proved are the eight barred
coefficients recovered at the unrestricted point

\[
 p=(1,0,0,0),\qquad v=(1,0,2,0),\qquad
 p^2=1,\quad v^2=5,\quad p\cdot v=1,\quad
 p^2v^2-(p\cdot v)^2=4.
\]

The eight barred tensors have nonzero evaluation determinant
\[
 (\epsilon^{\dot b\dot c}p_{+\dot b}v_{+\dot c})^{12}.
\]
Every original tensor entry is then checked at each of the four
momentum bidegrees. All six tensors containing one or both original
gaugino equation polynomials remain in the coefficient table.

The primary reconstruction verifies 5,632 original-entry identities.
An independent fraction-arithmetic solver reconstructs them again,
checks all 880 reported coefficients against the primary file, and
checks the full all-momentum source-factor exchange and fermion
exchange identities. No amplitude is obtained by rational recovery
from floating-point data.

## 4. Complete graph accounting and fresh replay

For each of the two source dotted indices:

| Quantity | Exact count |
| --- | ---: |
| Original evanescent-source Wick contractions | 7,752 |
| Original action-breaking Wick contractions | 2,016 |
| Ordinary-action representatives | 1,616 |
| Exact external-hatted-derivative zeros | 384 |
| Exact massless polynomial self-edge zeros | 360 |
| Remaining representatives | 872 |
| Two-element source-factor orbits evaluated | 436 |

The full result therefore accounts for **19,536** original contractions
through **872** exact evaluations. The source exchange transports
\(A\leftrightarrow B\) explicitly, with \(C,D,E\) fixed. Every original
Wick multiplicity and full Majorana-slot sign is retained. The largest
proper inner Taylor degree is four, and the denominators retain the
full outer hatted cross and square terms.

The [mixed one-loop gate](two_loop_mixed_one_loop.md) reproduces the
independently frozen pair densities in 14,376 exact checks, including
all sixty-four spinor/spinor/vector outputs for each source dot and the
nonzero odd-source action-breaking sign. The leading two-loop
hatted-rank, source-transport and chirality certificates pass 15,027,
6,721 and 13,602 exact checks respectively.

A fresh full evaluation, using the
[exact tensor attachment order](two_loop_mixed_contraction_order.md),
started with no reference amplitude or checkpoint. Every one of its
872 prepared graph tensors agrees with the reference. For the 323
reference records retaining separate bare and proper-forest arrays,
those complete arrays agree separately. The full **7,291,997-byte**
decompressed audit is byte-identical, with SHA-256

    70fda437c276f9c4a11e0cf97b518023c6cce71988bbcc2d2bb58c90d76dee35

The preserved
[individual-graph audit](two_loop_mixed_reconstruction_review_graphs.jsonl.gz)
also permits the independent reaggregation to run without a transient
checkpoint.

The fresh complete regeneration commands are

    python stage28/two_loop_mixed_ordered_reproduce.py --check --workers 4
    python stage28/two_loop_mixed_reconstruct.py --check
    python stage28/two_loop_mixed_reconstruction_review.py --check

The first command repeats the full one-loop gate before evaluating
all two-loop orbits. The second repeats the global tensor reconstruction
and its complete original-entry comparisons. The third independently
reaggregates every original contraction and recovers the coefficients.
All machine coefficients are exact Gaussian rationals.
