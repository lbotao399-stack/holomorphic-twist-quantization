# Independent complete topology audit: field strength times gaugino

`dr_g3_f_scope.py` starts with every renormalizable pure-SYM vertex of coupling
order at most three, including the ghost and quartic gauge vertices. It does
not start from the successful sequence list of the amplitude runner. The four
source categories are constructed independently, retaining each barred/hatted
vector branch and the slot on which every derivative acts. The external fields
are exactly two original gauginos and one original gauge field; every external
index stays free.

In a one-particle-irreducible one-loop graph, every vertex is on the cycle and
has exactly two internal slots. The program enumerates every ordered choice of
those slots, tests every internal species and hatted-index match, and assigns
the three labelled external fields. At zero external momentum, a derivative
on an external slot is explicitly excluded. The entries counted below are
labelled tensor-branch attachments **before** spinor/colour tensor zeros and
the ring orientation factor \(1/2\).

| Source category | All candidate words, including ghost and quartic | Allowed words | Attachments | Numerator degree |
|---|---:|---:|---:|---:|
| Linear \(E_{\mathfrak f}\bar\lambda\) | 33 | 2 | 256 | 4 |
| Nonlinear \(E_{\mathfrak f}\bar\lambda\) | 10 | 3 | 80 | 2 |
| \(\Delta_0\) and linear \(\mathfrak f\bar\lambda\) | 29 | 5 | 864 | 4 |
| \(\Delta_0\) and nonlinear \(\mathfrak f\bar\lambda\) | 6 | 2 | 192 | 2 |

All 1,392 attachments have precisely coupling order three and logarithmic
ultraviolet degree. The allowed sequences, with `gg` denoting the original
\(\Lambda V\Lambda\) vertex, are

| Category | Allowed ordered sequence | Attachments |
|---|---|---:|
| Linear \(E\) | `gg, gg, gg` | 128 |
| Linear \(E\) | `gg, 3g, gg` | 128 |
| Nonlinear \(E\) | `gg, gg` | 32 |
| Nonlinear \(E\) | `gg, 3g` | 24 |
| Nonlinear \(E\) | `3g, gg` | 24 |
| Linear \(O\) | `Delta0, gg, gg` | 96 |
| Linear \(O\) | `gg, Delta0, gg` | 192 |
| Linear \(O\) | `gg, gg, Delta0` | 96 |
| Linear \(O\) | `Delta0, gg, 3g` | 240 |
| Linear \(O\) | `3g, gg, Delta0` | 240 |
| Nonlinear \(O\) | `Delta0, gg` | 96 |
| Nonlinear \(O\) | `gg, Delta0` | 96 |

Every other original-vertex word is excluded by the explicit enumeration, not
by its amplitude being presumed zero. In particular, no ghost or quartic
vertex contributes. After this independent enumeration, the script verifies
that the amplitude-input lists in `dr_g3_f_vertices.py` contain every allowed
word. Omitting the three-gluon vertex or either nonlinear source loses nonzero
sets of candidate attachments; both omissions are negative controls.

## Complete radial integrals and angular pole factors

The linear-source families have angular rank four and the nonlinear-source
families have angular rank two. They therefore have different angular
factors. With \(n=d-4\), the factorization used by the engine is

| Angular rank | Angular denominator | Numerator over \((4+n)(6+n)\) | Angular pole-factor contribution for constant numerator | Radial contribution cancelling that term |
|---|---|---|---|---|
| 0 | 1 | \((4+n)(6+n)\) | 0 | 0 |
| 2 | \(4+n\) | \(6+n\) | \(1/8\) | \(-1/8\) |
| 4 | \((4+n)(6+n)\) | 1 | \(5/144\) | \(-5/144\) |

The fourth column is \(-2\partial_n\) of the reciprocal angular denominator
at zero. It is an **angular pole-factor contribution**. It is not the complete
finite massive integral for a numerator with a nonzero constant coefficient.
The exact radial integral includes the factor
\[
\frac{(2+n/2)_j}{(j+1)!},
\qquad
\frac{(2+n/2)_j}{(j+1)!\prod_{i=0}^{j-1}(4+n+2i)}
=\frac1{2^j(j+1)!},
\]
where \((2+n/2)_j=\prod_{i=0}^{j-1}(2+n/2+i)\), with empty product one.
For a positive infrared mass \(m\), the complete tensor integral is
\[
\mu^{2\varepsilon}\int\frac{d^{4-2\varepsilon}\ell}{(2\pi)^{4-2\varepsilon}}
\frac{\ell_{\mu_1}\cdots\ell_{\mu_{2j}}}
     {(\ell^2+m^2)^{j+2}}
=
\frac{(4\pi\mu^2/m^2)^\varepsilon\Gamma(\varepsilon)}
     {16\pi^2\,2^j(j+1)!}
\sum_{\text{pairings}}\prod_{(a,b)}\delta_{\mu_a\mu_b}.
\]
Thus the rank-dependent finite contribution of the radial factor cancels the
angular contribution shown in the table. The remaining ordinary common
finite part multiplies the constant numerator coefficient.

**Required condition for the physical evanescent answer:** the numerator's
constant coefficient must vanish separately for each source category and
fixed angular rank, with the vertex-sequence pole checks retained. The
amplitude packet verifies these zeros. Under that condition, radial finite
terms multiply zero, and the scalar-pole extraction used by the engine gives
the complete evanescent residue. It is not justified by a cancellation of
poles between unequal tensor ranks.

The script checks the exact gamma/product identity, both opposing
rank-dependent finite terms, and the common-denominator representation at
ranks zero, two and four. The runner combines the powers of \(n\) carried by
the hatted Clifford loops and by the common-denominator numerator before
extracting coefficients. These exact pole-factor data must not be described
as ordinary renormalized finite amplitudes outside the verified vanishing-pole
sectors.

## Independent audit of checked integer contractions

For real and imaginary integer tensor numerators bounded in absolute value by
\(A\) and \(B\), a contraction with \(m\) summands has each output bounded by
\(2mAB\). This bounds each elementary product, each partial dot-product sum,
and the final sum or difference of the two real dot products. The implemented
check requires that bound to be strictly less than \(2^{62}\), so signed
64-bit operations cannot overflow. The denominator is a Python integer and
is not subject to machine-integer overflow. The analogous bounds for tensor
addition and multiplication by a Gaussian rational are also sufficient.

The independent review found an input-range issue in the first constructor:
machine `abs` on the minimum signed 64-bit integer could overflow before the
check, and conversion from an unsigned array could wrap. The revised
constructor first computes extrema as Python integers, validates the bound,
and only then converts to signed storage. The concrete controls
\(-2^{63}\), \(2^{64}-1\) in unsigned storage, and an object integer \(2^{100}\)
are all rejected. The 45 exact contraction/addition/scaling comparisons pass.
No floating-point operation enters a physical coefficient.

Run:

```bash
python stage26/dr_g3_f_scope.py
python stage26/dr_g3_tensors.py
```

The topology/dimension certificate records 50 passing exact checks. This audit
supports the separately evaluated full field-channel result; it does not
replace the amplitude tensors or claim a regulator-independent representative.
