# Independent complete mixed two-loop reconstruction

The full prepared graph sum for
\(\mathfrak f^A\mathfrak f^B\bar\lambda^E_{\dot a}
\to\Lambda^C(p)\Lambda^D(v)\), at coupling degree three, has been
independently reassembled and reconstructed. Both input dotted indices,
all original output spinor entries, every literal colour factor, all
four momentum bidegrees, all Laurent orders, and all scalar logarithms
are checked.

The complete coefficients are in
[two_loop_mixed_coefficients.json](two_loop_mixed_coefficients.json)
and independently repeated in
[two_loop_mixed_reconstruction_review.json](two_loop_mixed_reconstruction_review.json).
The physical source/partner identification uses the separate
[chiral_mixed_source_matching.md](chiral_mixed_source_matching.md)
and [two_loop_mixed_bulk_counterterms.md](two_loop_mixed_bulk_counterterms.md).
This reconstruction does not infer those identities from agreement
of numerical tensors.

## 1. Complete graph accounting

The review starts with the frozen audit of all 872 evaluated source-orbit
representatives:
[two_loop_mixed_reconstruction_review_graphs.jsonl.gz](two_loop_mixed_reconstruction_review_graphs.jsonl.gz).
It checks the scientific-source hashes in the audit header, regenerates
the original graph census, and visits every original representative once.

| Quantity | Exact count |
|---|---:|
| Original Wick contractions | 19,536 |
| Representatives after ordinary-vertex/Majorana symmetries | 3,232 |
| Representatives with proved original graph zeros | 1,488 |
| Remaining representatives reconstructed by source transport | 1,744 |
| Evaluated two-element source orbits | 872 |
| Nonzero scalar tensor entries transported before summation | 4,258 |
| Nonzero scalar tensor entries after the complete sum | 340 |

Only the two original even field-strength factors are interchanged.
The map exchanges the free source labels \(A,B\); it holds \(C,D,E\)
fixed. Both original Majorana output slots remain ordered. The
source-first \(\Delta_0\) sign is negative because the original mixed
source is odd.

The independent implementation relabels the literal \(F\) factors,
counts their antisymmetry signs, enumerates all dummy-index renamings,
and restores each original contraction multiplicity. It sums every
bare graph and proper-forest contribution before comparing with the
published prepared tensor. No Jacobi relation, colour trace, rank
identity or external-colour identification is used.

All 340 final nonzero scalar entries agree exactly with
[two_loop_mixed_all.json.gz](two_loop_mixed_all.json.gz).
Its decompressed SHA256 is

```text
70fda437c276f9c4a11e0cf97b518023c6cce71988bbcc2d2bb58c90d76dee35
```

The preserved graph audit has decompressed SHA256

```text
9eaf8781517e037778382c28b42b1f1d8fb1572d51434e108ab62856e04a20ac
```

## 2. The complete Lorentz space and the all-momentum zero theorem

The source has left spin two and right spin one half. Its selected
supercharge variation has left weight three halves, but can belong to
left spin three halves **or** five halves. The initial eighteen-column
basis omitted the latter possibility; that omission was identified
before the amplitude was certified.

The corrected complete basis contains twenty covariants:

| Output spinors and left spin | Momentum bidegree \((0,3)\) | \((1,2)\) | \((2,1)\) | \((3,0)\) |
|---|---:|---:|---:|---:|
| Two barred gauginos, spin \(3/2\) | 1 | 3 | 3 | 1 |
| Two undotted gauginos, spin \(3/2\) | 1 | 4 | 4 | 1 |
| Two undotted gauginos, spin \(5/2\) | 0 | 1 | 1 | 0 |
| Either mixed chirality | 0 | 0 | 0 | 0 |

The twenty-covariant certificate was independently replayed: 514 checks
pass, including the raising/weight identities for the two additional
covariants. At the graph calculation's momentum fixture the four
complete ranks are \(2,7,7,2\). A second unrestricted fixture raises
them to \(2,8,8,2\). Thus a single fixture does not determine arbitrary
twenty-component data.

For this particular original graph family there is a separate
all-momentum theorem:
[two_loop_mixed_chirality.py](two_loop_mixed_chirality.py).
Its 13,602 checks, together with the independently replayed 6,721
local tensor checks and 15,027 complete cross-chain hatted-rank checks,
prove that every undotted or mixed output is identically zero.

The proof traverses both endpoint patterns. A constant-to-external
fermion chain with a surviving metric hatted word ends on a barred
gaugino. A constant-to-constant chain has inconsistent original
chirality; its external-to-external companion is multiplied by zero.
The only possible nonmetric rank-three pairs have an adjacent original
source/propagator product
\[
\hat{\slashed k}\hat{\slashed k}=-\hat k^2 .
\]
Its rank-three exterior part is zero before Taylor expansion,
pole extraction or integration. No general odd-word deletion is used.

This global theorem sets all twelve undotted coefficients to zero for
every momentum. It permits recovery of the eight barred coefficients
from the first unrestricted fixture while still checking all thirty-two
original entries. Observing zero undotted entries at the fixture would
not have been sufficient.

## 3. Independent exact extraction

The primary recovery routine is not called. Arithmetic uses an
independent pair of Python fractions for each Gaussian rational
coefficient. An independently written Gauss–Jordan elimination solves
the complete thirty-two-entry system separately at each of the four
momentum bidegrees. Every original equation is then re-evaluated.

| Check | Exact count |
|---|---:|
| Original tensor reconstruction equations | 5,632 |
| Comparisons with the primary twenty-coefficient records | 880 |
| All-momentum source-factor exchange identities | 880 |
| All-momentum ordered-fermion exchange identities | 880 |
| Complete original-spinor entries in the concrete Lie-algebra check | 32 |

The two exchange checks concern the reconstructed momentum polynomials,
not only the fixture. Interchanging \(A,B\) preserves the coefficient.
Interchanging the ordered output triples \((C,p,a)\) and \((D,v,b)\)
changes its sign. The explicit eight barred momentum tensors are
permuted and compared with every literal colour tensor after its
independent antisymmetry/dummy renaming.

The additional concrete Lie-algebra check starts from the independently
reassembled raw matrices. It sets \(F_{abc}=\epsilon_{abc}\),
\(\epsilon_{012}=1\), \(A=B=E=0\), \(C=1\), \(D=2\), and sums every
internal adjoint index over \(0,1,2\). All thirty-two finite tensor
entries agree with the primary certificate; its source-dotted-zero,
two-barred-plus entry is exactly \(5/24\) in units
\(g^3/(16\pi^2)^2\). This verifies a nonzero value after imposing actual
Lie-algebra relations. The full unreduced colour answer remains in
both coefficient files.

The findings are:

* The \(E\) family has sixteen nonzero colour/Laurent records.
* The \(\Delta_0\) family has twelve nonzero records and is retained.
* Their total has six finite unreduced colour tensors and ten simple-pole
  colour tensors.
* All scalar logarithms and all zeta coefficients cancel exactly.
* All twelve Lorentz-allowed undotted covariants are zero by the global
  original-tensor theorem.
* Overall minimal subtraction removes the displayed simple poles and
  keeps every finite original-index coefficient.

No proper source forest, nonzero action-breaking family, equation-of-motion
tensor or finite colour structure is omitted in the extraction.

## 4. Reproducibility

All needed evaluated graph records are preserved in the compressed audit,
so this review does not depend on a transient execution checkpoint:

```bash
python stage28/two_loop_mixed_reconstruction_review.py --check
```

The default command reassembles the complete graph audit, replays the
global chirality certificate, reconstructs every original entry with
independent rational arithmetic, compares every primary coefficient,
and checks both all-momentum exchange identities. It rejects floating
coefficients, missing graph records, mismatched scientific-source hashes,
underdetermined extraction, a nonbarred entry contradicting the global
theorem, or any disagreement in a complete tensor.

