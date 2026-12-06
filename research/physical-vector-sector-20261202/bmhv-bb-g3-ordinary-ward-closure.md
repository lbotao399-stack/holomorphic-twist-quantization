# Contracted bb: a fully sewn ordinary g³ Ward projection

We evaluate the ordinary and directly marked one-loop expressions
independently in the untwisted Majorana BMHV scheme, at order $g^3$.
Use $d=4-2\epsilon$, shifted Feynman gauge, and the same pinned
projected uniform $\overline{\mathrm{MS}}$ convention and finite
bulk restoration as in the [contracted local result](bmhv-bb-full-renormalized.md).
This is a complete ordinary check at **one nonexceptional
three-exterior-field spin and momentum projection**, not the full
three-field amplitude or a result for all one-loop operators.

## Exterior projection

The exterior fields, momenta and colors are
\[
\begin{array}{c|c|c|c}
\text{field} &\text{momentum}&\text{polarization}&SU(2)\text{ color}\\
\bar\lambda_{\dot1}&(1,0,2,0)&\bar\lambda_{\dot1}=1&1\\
V_\mu&(0,1,0,1)&(1,0,0,1)&2\\
V_\nu&(1,-1,1,0)&(0,1,1,-1)&3
\end{array}
\]
with all other gluino components zero. The insertion has the
negative total exterior momentum. Both vector polarizations and
the noncommuting colors are kept before the Ward replacements.

## Independent integrations

1. The seven upper source branches in the
   [ordinary box census](bmhv-bb-g3-ordinary-box-cuts.md) are
   integrated with the complete barred numerator. This now
   retains the lower-master and finite rational terms of the
   box integrands, not just the maximal residue.
2. The lower source contribution varies the two-field
   order-$g^2$ source using the nonlinear classical Majorana
   Euler vertex, the quadratic rigid gluino variation, and the
   quadratic vector Euler vertex. The resulting source momenta
   are the pair sums dictated by these sewn tree vertices.
   Each lower ordinary UV pole is also checked by Taylor-first
   angular integration.
3. The ordinary bulk terms include both signed quadratic
   form factors sewn to the cubic tree source, and both the
   Majorana cubic action and the rigid vector-antifield cubic
   amplitudes sewn to the quadratic tree source. The cubic
   amplitudes are integrated on the declared projection, not
   inferred from the source Ward identity. The tree sources
   obey their classical identity with the nonlinear Euler
   terms; no external equation of motion is imposed. A
   separate first-order Taylor expansion checks every upper
   and bulk UV pole and obtains the explicit finite hat terms.

For the remaining tensor integrals, the loop is projected onto
the span of the independent route differences as in the box
calculation. The transverse angular moments are kept through
order $\epsilon$, so an ordinary rank factor multiplying a pole
can give a finite rational term. After canceling inverse
propagators, powers of a canceled inverse propagator are
powers of the **full** $d$-dimensional norm. In a reduced
route basis a missing denominator equals the first live
denominator plus a constant and a term linear in the loop
momentum. Its transverse terms are averaged with the reduced
space's dimension, not with a new four-dimensional norm.
This gives a recursive finite reduction to the scalar
bubble, triangle, and box masters, including any repeated
route. Six independent convergent Cartesian tensor tests,
including genuinely doubled boxes, were checked against
grouped Duffy integration with maximum deviation below
$3\times10^{-15}$.

## Result

The upper source, lower source, and sewn bulk ordinary pole
residues are $-12$, $16$, and $-4$ in the signed engine
normalization, respectively. The three box coefficients
vanish separately. The surviving triangle coefficients of the
upper-plus-lower sum are $(3+i)$ at squared separations
$(2,5,7)$ and $(-17-18i)$ at $(3,5,14)$. Direct bulk sewing
gives the negatives of these coefficients. All bubble
logarithms and the scale logarithm also cancel exactly.
The remaining finite terms in that normalization are
\[
 \underbrace{-\frac{35}{12}-\frac{5i}{2}}_{\text{ordinary barred sum}}
 +\underbrace{\frac{25}{4}-\frac{3i}{2}}_{\text{explicit hat residues}}
 =\frac{10}{3}-4i .
\]
A new direct Wick contraction of the marked operator source
and of the marked bulk insertion gives, separately,
$10/3-4i$ and $0$ on this projection. Neither result is used
as input for the ordinary integrals. Multiplying the
quadratic curvature-source normalization by $-1/4$ gives,
for literal $bb$ with the common rigid ghost stripped,
\[
 \boxed{\left.s_1(bb)\right|_{\bar\lambda_{\dot1}VV,\ \mathrm{probe}}
       =\frac{g^3}{(4\pi)^2}\left(-\frac56+i\right).}
\]
This check does not claim arbitrary external momenta or
polarizations, the $g^4$ finite ordinary cancellation, or
all exterior antifield channels.

## Replay

Run beside the earlier derivative scripts with the established
Stage 25/35 sibling engines:
```sh
python bmhv-routed-finite-masters.py
python check-bb-g3-ordinary-upper-finite.py out/bb-g3-ordinary-upper-finite-s0.json
python check-bb-g3-ordinary-upper-hats.py out/bb-g3-ordinary-upper-hats-s0.json --barred out/bb-g3-ordinary-upper-finite-s0.json
python check-bb-g3-ordinary-lower-source.py
python check-bb-g3-ordinary-bulk-sewing.py
python check-bb-g3-ordinary-assembly.py
```
