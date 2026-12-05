# Direct \(g^2\) BMHV bulk-defect vector bridge on the \(bb\) insertion

This checks one previously separate part of the sourced Ward
identity: a **reducible** vector bridge connecting the
\(\xi^1\) bulk master-equation defect bubble to the quadratic
curvature part of \(bb\).
The physical exterior packet is \(V(p),\lambda(q)\), with the
four-dimensional vector and Majorana polarizations unrestricted.
The composite insertion absorbs \(p+q\); no zero-transfer
condition or external field equation is used. The restoring
counterterm is the pure-\(F^2\) representative of the
[pinned bulk calculation](../../article_current/sec2_primer.tex).

## Direct bulk calculation

Generate the bubble with one cubic three-gaugino vertex from
\(\frac12\{S_d,S_d\}_d\) and one ordinary gaugino-vector vertex,
keeping all Majorana Wick attachments and both barred and hatted
propagator numerators. At this coupling order the cubic defect
supplies one explicit \(g\) and the ordinary vertex the other.
The same Cartesian amplitude results from two integrations:
Taylor expansion of the propagator denominators before integration,
and combining the two denominators and shifting the loop before
extracting the radial pole. The latter is a degree-two polynomial
in the bubble Feynman parameter; Simpson weights integrate it
exactly. The Wick and underlying hatted spin-chain construction
remain those of the Stage 25 model.

The surviving record comes from the hatted term in the defect
and the barred ordinary vertex. There is no ordinary pole.
In the Euclidean \(e^S\) engine conventions, put
\[
 R_\mu=i\,\xi^{\mathsf T}C_4\bar\gamma_\mu\lambda,\qquad
 T_{\mu\nu}(q)=q^2\delta_{\mu\nu}-q_\mu q_\nu .
\]
The computed finite residue, *before* contracting the displayed
pair of color tensors, is
\[
 \frac{g^2}{(4\pi)^2}\left(-\frac{2}{3}\right)
 F_{Aij}F_{Bij}\,V^A_\mu T_{\mu\nu}(q)R^B_\nu .
\]
The Stage 25 Hermitian-generator convention has
\(F_{Aij}F_{Bij}=-C_{\rm adj}\kappa_{AB}\).
Thus in this engine the coefficient of \(VTR\) is
\(+2g^2C_{\rm adj}/[3(4\pi)^2]\).
The pure-\(F^2\) counterterm enters the \(e^S\) weight with
a minus sign; its quadratic classical variation has the
same tensor with coefficient
\(-2g^2C_{\rm adj}/[3(4\pi)^2]\).
This is the same restored pair as in the manuscript's
\(e^{-S}\) convention, not an independent choice of sign or a
finite change of the composite source.

## Sewing with arbitrary source transfer

For clarity, temporarily use the Stage 25 source normalization
\(\mathfrak f=i\widehat f/2\). Its conversion to the literal
\(bb=\kappa(\widehat f,\widehat f)/16\) multiplies both bridge
terms by the same constant. Denote the linear curvature covector
by \(X_\mu(k)\), so that \(\mathfrak f^{(1)}(k,V)=X(k)\cdot V\).
Its transversality \(X(k)\cdot k=0\) is an algebraic identity
of the source, not a condition on the external vector. The
shifted Feynman-gauge bridge carries the factor
\(\delta_{\mu\nu}/q^2\); hence
\[
 \frac{X_\mu(q)T_{\mu\nu}(q)}{q^2}=X_\nu(q) .
\]
After the two assignments of the unvaried source curvature,
the loop bridge is therefore local and nonzero by itself:
\[
 \frac{4g^2 C_{\rm adj}}{3(4\pi)^2}
   \kappa\big(X(p)\!\cdot V(p),\,X(q)\!\cdot R(q)\big)
\]
in the temporary normalization, before the common overall sign
of the defect term in the sourced identity. The tree bridge from
the restoring bulk counterterm is its negative. They cancel as
polynomials for independent \(p,q\). In particular a locality
test alone would not justify throwing away the loop bridge:
the bridge propagator denominator has already canceled.

The replay compares both UV integrations, verifies the full
transverse polynomial, and checks the bridge identity and
its nonzero numerator in exact polynomial arithmetic.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/replay-bmhv-bb-g2-bulk-bridge.py" stage25
```

This check does not extrapolate to the non-Abelian higher
orders or to \(\xi^2\) exterior antifields. Nor does it
subtract the finite source-partner graph. The independently
reintegrated primitive marked diagrams are not included in
either bridge amplitude.
