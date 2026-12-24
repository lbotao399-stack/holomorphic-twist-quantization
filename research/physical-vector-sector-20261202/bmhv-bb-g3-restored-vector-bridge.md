# Direct \(g^3\) BMHV cubic bulk-defect core and its vector bridge to \(bb\)

In the pinned shifted Feynman gauge, compute the projected
\(\xi^1\) bulk core with one physical Majorana gaugino and two
barred vectors. This is a **bulk** core, with its momenta
\(k+p+q=0\). The two vector momenta \(p,q\) are independent.
The new diagrams are the cubic defect insertion
\(\frac12\{S_d,S_d\}_d\) and two ordinary gaugino-vector vertices
on the gaugino triangle. Use the same action and normalization
as the [bilinear core](bmhv-bb-g2-restored-vector-bridge.md).
No source Ward identity is used to determine the triangle.

## Bulk result

Let \(S_V=\int\kappa(F_{\mu\nu},F_{\mu\nu})/4\),
and \(R_\mu=i\xi^{\mathsf T} C_4\bar\gamma_\mu\lambda\)
in the Euclidean \(e^S\) engine conventions.
The cubic variation
\(\delta_R[S_V]_{\rm cubic}\) is computed directly by replacing a
vector by \(R\) in the tree cubic vertex. In momentum space,
after stripping the common structure constant and \(g\), its
bilinear-vector polarization polynomial is
\[
 i\!\!\sum_{(a,b,c)\in S_3}\!\!
 \operatorname{sgn}(a,b,c)\,
 (p_a\cdot V_b)(V_a\cdot V_c),\quad
 (p_0,p_1,p_2)=(-p-q,p,q),\quad
 (V_0,V_1,V_2)=(R,U,V).
\]
Ordinary external polarizations remain unrestricted.

The complete Majorana ring enumeration gives two finite
ordered records, one per exterior vector attachment order.
Each has the hatted defect and two barred ordinary vertices.
The separate Taylor-first integration and parameter-first
integration give identical Cartesian Gaussian-rational
polynomials. Combining three denominators and shifting the
loop leaves only the logarithmic moment of the rank-two
numerator. Its retained external-degree-one polynomial is
affine in the simplex weights, so its exact average is the
centroid value. There is no ordinary pole.

Each record is \(-2/3\) times the displayed tree **polynomial**
before evaluating the graph color. Its color word is
\(F_{Aij}F_{Bik}F_{Cjk}\); in the Hermitian-generator
conventions this is \(-C_{\rm adj}F_{ABC}/2\).
This follows by antisymmetrizing the last two adjoint matrices
and using their commutator and
\(F_{Aij}F_{Bij}=-C_{\rm adj}\kappa_{AB}\).
The overall loop core is consequently
\[
 \frac{2g^2 C_{\rm adj}}{3(4\pi)^2}\,
          \delta_R[S_V]_{\rm cubic}.
\]
It is already of order \(g^3\), since the classical cubic
variation contains one \(g\). The selected pure-\(F^2\) bulk
restoration gives the opposite cubic variation in the \(e^S\)
convention, just as for the bilinear core.

## Sewing the cancelling pair

For example sew the \(q\) vector leg of the core via
\(\delta_{\mu\nu}/q^2\) to a linear \(f_{++}\) factor of the
quadratic \(bb\) source. Place the remaining exterior vector on
the other source factor with independent incoming momentum \(r\).
One substitutes the linear curvature covector at \(-q\) in
the \(V\) slot of the core polynomial. There is no constraint
on \(r\) from translation invariance of the bulk calculation:
the source insertion absorbs the net exterior transfer.

The two bridge numerators are equal and opposite in this
sewing. Unlike the bilinear core bridge, the individual cubic
core bridge need not be local: the numerator of this sewn
term gives a nonzero polynomial remainder modulo \(q^2\).
The replay verifies that remainder as well as the **exact**
vanishing of the sum with the restoring bridge. Sewing the
opposite vector slot follows by exchange. Other tree sewings
of these verified equal-and-opposite core tensors preserve
the cancellation by linearity. This is not a claim to have
evaluated the \(\xi^2\) antifield core, the four-leg bulk
defect, or the independently subtracted finite source partner.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/replay-bmhv-bb-g3-bulk-bridge.py" stage25
```
