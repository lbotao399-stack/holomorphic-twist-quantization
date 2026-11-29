# Complete cubic-antiscalar partner into two Majorana fields

The actual classical partner of the original chiral source contains

\[
-\frac{i\sqrt2}{2}
\sum_{m,n}\bar y^{jmn}\bar\phi_i\bar\phi_m\bar\phi_n.
\tag{1}
\]

At massless zero gauge coupling, this packet completes its ordinary
two-loop insertion into \(\Psi^{k\alpha}(0)\) and
\(\Psi^{\ell\beta}(p)\), at degree \(y^3\bar y\), with
\(p^2>0\) and full independent \(\hat p\).

The complete open two-Majorana vertex is

\[
\boxed{\begin{aligned}
&\frac{i\sqrt2}{(16\pi^2)^2}
\left(\frac14-\frac{\hat p^2}{2p^2}\right)
\sum_{a,b,c,d}\bar y^{jab}
\Big[
y_{icd}y_{kac}y_{\ell bd}
+y_{ikc}y_{acd}y_{bd\ell}
+y_{i\ell c}y_{acd}y_{bdk}
\Big]
\\[-2pt]
&\hspace{35mm}\times
\left[C_d\frac{1+\gamma_5}{2}\right]_{\alpha\beta}.
\end{aligned}}
\tag{2}
\]

The Majorana density has an additional factor \(1/2\) relative
to (2). The hat-free density coefficient of each of the three
displayed flavour tensors is therefore
\(i\sqrt2/[8(16\pi^2)^2]\). In the source Ward difference
\((S,R^{(2)}\mathcal O)-R^{(2)}s_0\mathcal O\), this actual
partner is subtracted, including its complete open matrix.

## 1. Complete original census

The source (1) supplies three antiscalars. At the stated coupling
degree, the only action pool for two Majorana outputs has three
holomorphic Yukawa vertices. An auxiliary vertex would leave an
unpaired auxiliary field without an additional antiholomorphic
coupling. The three scalar propagators connect the source to the
three Yukawa vertices.

After choosing the two external Majorana slots, there are two
internal fermion propagators. A one-particle-irreducible graph must
place them on the unique open path through all three Yukawa vertices.
Putting both external Majoranas on the same vertex instead creates
a scalar bridge to that vertex.

The full original census is

| Original source and action vertices | Reducible connected contractions | Irreducible contractions |
|---|---:|---:|
| (1) and three holomorphic Yukawa vertices, two Majorana outputs | 252 | 288 |

There are six raw flavour entries with 48 contractions each. The
symmetry of \(\bar y^{jab}\) and relabelling the summed indices
combine these into exactly three canonical flavour classes:

| Attachment of the source antiscalar \(\bar\phi_i\) | Flavour product, including \(\bar y^{jab}\) | Original contractions |
|---|---|---:|
| Middle vertex of the fermion path | \(\bar y^{jab}y_{icd}y_{kac}y_{\ell bd}\) | 96 |
| Endpoint with output momentum zero | \(\bar y^{jab}y_{ikc}y_{acd}y_{bd\ell}\) | 96 |
| Endpoint with output momentum \(p\) | \(\bar y^{jab}y_{i\ell c}y_{acd}y_{bdk}\) | 96 |

The original source antiscalar slot carrying \(i\) is distinguished
throughout the enumeration. Its position in this table is derived
from the actual scalar propagator attached to that slot.

Each class has no proper ultraviolet candidate. The associated
\(\phi F\) output pool, containing two holomorphic Yukawa vertices
and one holomorphic auxiliary vertex, has 60 connected reducible
and 12 disconnected contractions, with no irreducible contraction.
This separate zero is a census statement about the actual partner.

## 2. Original tensor and normalization

Order the fermion path from the output of momentum zero to the
output of momentum \(p\). Its two propagator momenta are
\(k,\ell\). The scalar spokes then have momenta
\(k,k-\ell,\ell+p\). The complete denominator is

\[
(k^2)^2\ell^2(\ell+p)^2(k-\ell)^2.
\tag{3}
\]

Which source antiscalar attaches to a spoke changes only the flavour
factor. All three fields in (1) are undifferentiated scalars, so it
does not change (3) or the numerator routing.

The calculation uses the original source factor
\(-i\sqrt2/2\), all three holomorphic Yukawa halves,
the original \(1/3!\), both fermion factors
\(-i\slashed k C_d^{-1}\), and every Majorana Wick sign. Each
96-contraction sum gives the full open numerator

\[
i\sqrt2
\left[
C_d\frac{1+\gamma_5}{2}
\widehat{\slashed k}\widehat{\slashed\ell}
\right]_{\alpha\beta}.
\tag{4}
\]

The certificate literally replays all 288 original contractions in
one and three hatted Clifford directions. It compares all 64 and
256 open matrix entries for each of the three classes. Thus the
common numerator and relative coefficient in (2) follow from six
complete matrix replays, independently of the raw counts alone.

The hatted tensor in (4) is the original nondegenerate charge
tensor. It is not a source-state contraction and is not identified
with the rank-one tensor formed from the ordinary source row and
the rigid supersymmetry ghost row.

## 3. Exact integration and forests

The integral of (4)/(3) was independently derived in the preceding
[primitive source calculation](chiral_primitive_sources.md) and its
[separate review](chiral_primitive_review.md). The new census and
literal routing show that it applies to every class in (2).

With the common factor
\(e^{2\gamma_E\epsilon}(\mu^2/p^2)^{2\epsilon}/(16\pi^2)^2\)
removed, its exact coefficient is

\[
\frac{\Gamma(1+2\epsilon)\Gamma(1-\epsilon)^3}
     {\Gamma(1-3\epsilon)}
\frac{
(1-\epsilon)
-2(1-2\epsilon)\hat p^2/p^2
}{
2(1+\epsilon)(1-2\epsilon)(1-3\epsilon)(2-3\epsilon)
}.
\tag{5}
\]

Equation (5) is finite and equals \(1/4-\hat p^2/(2p^2)\)
at \(\epsilon=0\). There is no overall source pole or scale
logarithm. Every class has an empty proper forest; no proper
counterterm is omitted.

All inherited finite bulk insertions are absent in this coupling
and output sector. A two-point insertion cannot supply the missing
scalar endpoints of the cubic-antiscalar source. A one-loop
holomorphic Yukawa or four-scalar restoring insertion would bring
an additional antiholomorphic coupling. Independent finite partner
and coupling changes are zero in the specified normalization.

The original integral has the following radial powers:

| Region | Radial power |
|---|---:|
| \(k=0\) | \(-2\epsilon\) |
| \(\ell=0\) | \(2-2\epsilon\) |
| \(\ell=-p\) | \(1-2\epsilon\) |
| \(k=\ell\) | \(1-2\epsilon\) |
| \((k,\ell)=(0,0)\) | \(1-4\epsilon\) |
| \((k,\ell)=(-p,-p)\) | \(3-4\epsilon\) |
| \((k,\ell)=(0,-p)\) | \(2-4\epsilon\) |
| \(k\) large at fixed \(\ell\) | \(-2-2\epsilon\) |
| \(\ell\) large at fixed \(k\) | \(-2-2\epsilon\) |
| Both large with \(k-\ell\) fixed | \(-3-2\epsilon\) |
| Overall ultraviolet | \(-1-4\epsilon\) |

The common strip \(0<\operatorname{Re}\epsilon<1/2\) permits
the original integral before meromorphic continuation. There is
no hidden infrared subtraction in (5).

The middle flavour tensor is symmetric in \(k,\ell\); the two
endpoint tensors exchange with one another. Since
\([C_d(1+\gamma_5)/2]^T=-C_d(1+\gamma_5)/2\), their complete
sum has the required fermion antisymmetry under joint exchange
of both external spinors and their momenta.

## 4. Reproduction and scope

```sh
python stage31/chiral_partner_sources.py --check
```

The command regenerates the full census, exact Wick sums, Gamma
coefficient and infrared audit, then compares the complete
certificate byte for byte. An additional flavour class, a changed
slot normalization, a different tensor entry or a changed pole
fails the check.

This packet completes the actual cubic-antiscalar partner at the
stated \(y^3\bar y\) degree and \((0,p)\) output momenta. The
ordinary-source commutator, composed lower operation, full
two-output momentum dependence, derivative words and physical
supercharge remain separate calculations.
