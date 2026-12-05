# Parameter-first reintegration of the marked \(bb\) amplitudes through \(g^3\)

This is an independent momentum integration of the **primitive marked**
off-shell, pure-field \(g^2\) and \(g^3\) amplitudes in the pinned
Majorana BMHV calculation. It tests
\[
 bb=\frac{\kappa^{AB}(f_{++,A}+2it\lambda_A^{\ddagger-})
                 (f_{++,B}+2it\lambda_B^{\ddagger-})}{16}.
\]
The two source positions of the marked variation are both included.
On this external-field projection its varied factor is the hatted
gaugino equation, and its unvaried factor is the barred curvature.
Use \(d=4-2\epsilon\), ordinary shifted Feynman gauge, and the
[Stage 25 action and hatted Clifford conventions](../../stage25/model.py).
The integration uses neither the holomorphic result nor the old
graph amplitudes as input.

## Loop integral

For a ring with \(m\) propagators, choose loop momentum \(k\) with
denominators \((k+P_j)^2\); each \(P_j\) is a sum of independent
barred exterior momenta. Introduce simplex parameters \(x_j\) and
\[
 P(x)=\sum_jx_jP_j,\qquad
 \Delta(x)=\sum_jx_jP_j^2-P(x)^2 .
\]
Shift the loop variable to \(\ell=k+P(x)\) before doing any momentum
expansion. The combined propagator is
\((\ell^2+\Delta(x))^{-m}\), averaged with normalized simplex measure
\((m-1)!\,\mathrm dx\). The shift leaves all hatted momenta untouched.
The coefficient of the radial integral of \((\ell^2)^j\) is
\[
 (4\pi)^{-d/2}\Delta^{\,d/2+j-m}
 \frac{\Gamma(j+d/2)\Gamma(m-j-d/2)}{\Gamma(d/2)\Gamma(m)} .
\]
After angular averaging and dropping degrees above the target local
counterpart, only two residues can contribute. In units of
\(1/[(4\pi)^2\epsilon]\), \(j=m-2\) gives \(1\);
\(j=m-1\) gives \(-m\Delta\). The latter has degree two in exterior
momenta and therefore cannot contribute at \(g^3\).
An auxiliary common infrared mass can be used in this derivation,
or nonexceptional barred exterior momenta can be kept before taking
the dimensionally allowed local coefficient. In the former option
an extra term proportional to the auxiliary mass squared is not the
local massless degree-two coefficient.

The angular factor for even barred powers \(a_\mu\) and \(r\) hatted
loop momenta is
\(\prod_\mu(a_\mu-1)!!/\prod_{\ell=0}^{j-1}(4+2\ell)\),
where \(2j=\sum_\mu a_\mu+r\); the hatted pairings are supplied
separately by the Stage 25 contraction. Every nonzero marked term
carries \(n=d-4\) from its closed hatted contraction. Thus the
coefficient of \(n\) in the residue contributes a finite factor
\(-2\), with no ordinary pole. Higher powers of \(n\) vanish in
this limit. The algorithm checks for an ordinary pole rather than
assuming one can be dropped. No external antifields, open hatted
indices, source counterterms, or 1PR bridge terms are included.

At \(g^2\) all needed integrands are polynomials in the simplex
parameters of degree at most two. The normalized triangle average
uses the three permutations of \((2/3,1/6,1/6)\) with weights \(1/3\);
the normalized interval average uses Simpson weights. A second
degree-two quadrature uses the triangle vertices with weights \(1/12\)
and centroid with weight \(3/4\), and the interval endpoints with
weights \(1/18\) and the points \(1/4,3/4\) with weights \(4/9\).
At \(g^3\) the simplex centroid suffices because the retained
polynomial is affine. These rules follow, respectively, by matching
the simplex moments \(1\), \(1/m\), \(2/[m(m+1)]\), and
\(1/[m(m+1)]\) for \(1,x_a,x_a^2,x_ax_b\), \(a\ne b\).

## Result and replay

The direct parameter-first calculation agrees with **every**
previously recorded graph label, color signature, and exact
Gaussian-rational polarization polynomial: 14 records at \(g^2\)
and 110 at \(g^3\). Both \(g^2\) quadratures agree term by term.
The primitive double insertion with the bulk cubic master-equation
defect has no nonzero record at either order in these shapes.
The independent check concerns the radial/parameter integral;
the Wick enumeration and hatted Clifford reduction are inherited
from Stage 25 and not an independent derivation of that algebra.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/reintegrate-bmhv-bb-marked-simplex.py" stage25 2 /tmp/bb-g2.json
OPENBLAS_NUM_THREADS=1 python "$dir/reintegrate-bmhv-bb-marked-simplex.py" stage25 2 /tmp/bb-g2-alt.json --alt
OPENBLAS_NUM_THREADS=1 python "$dir/reintegrate-bmhv-bb-marked-simplex.py" stage25 3 /tmp/bb-g3.json
python "$dir/check-bmhv-bb-marked-simplex.py" /path/to/pinned/ff_offshell.json /tmp/bb-g2.json /tmp/bb-g2-alt.json /tmp/bb-g3.json
```

Use the [pinned Stage 36 table](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/stage36/ch3_2_3_5/out/ff_offshell.json)
for **comparison** only. Numerical tensor operations precede rational
recognition, so the integer polynomial agreement is checked explicitly
against the frozen record and is not an exact symbolic Clifford engine
from the outset. The existing [exact contracted check](bmhv-bb-stage36-exact.md)
applies to the identical diagrams. Finite source-partner subtraction
and the full BV differential are distinct steps.
