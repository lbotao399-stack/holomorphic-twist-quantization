# Undotted ordinary Ward rows and the full Majorana spin check

Use the contracted
\[
 \sum_A b_A b_A,\qquad b_A=-\frac14(\bar f_{++,A}+2it\lambda_A^{\ddagger-})
\]
in massless physical Majorana BMHV, \(d=4-2\epsilon\), and the same
fixed chiral rigid ghost \(t\) and gauge as in the
[dotted-polarization calculation](bmhv-bb-g3-minus-antifield-polarization-basis.md).
The ordered exterior fields are a gluino, a minus gluino antifield,
and, at \(g^3\), one vector. The coefficient contains two rigid ghosts.

## Why the undotted rows vanish at unrestricted momenta

The center element \((-1,+1)\) of physical
\(\operatorname{Spin}(4)=SU(2)_L\times SU(2)_R\) acts by \(-1\) on
the left doublet, by \(+1\) on the right doublet, and by simultaneous
inversion on all physical vectors. The barred curvature component has
even left weight under this element, the minus gluino antifield and
the chiral rigid spinor both change sign, and the completed source is
invariant. The external index of the undotted gluino also changes
sign, whereas the dotted one does not. This is a physical Lorentz
transformation of the dimension split, not a four-dimensional
\(\gamma_5\)-anticommutation assumption on the hats: the exact pinned
matrix \(P=\mathrm{diag}(-1,-1,1,1)\) preserves the charge-conjugation
pairing, anticommutes with the barred gamma matrices, commutes with the
physical factor of every hatted gamma, and multiplies both rigid
spinor rows by \(-1\). The replay checks these matrix identities.

For a term with \(k=0,1\) exterior vectors, removing \(t^2\) leaves
mass dimension five. The exterior field dimensions
\(3/2+5/2+k\) imply momentum degree \(1-k\) in four dimensions.
In a bare massless one-loop graph factor all denominators, including
tree propagators if present, as quadratic factors. For a monomial
with \(m\) momentum powers above \(N\) such factors, the degree
in four dimensions is \(4+m-2N\). Thus the numerator parity under
inversion of all incoming and loop momenta is \((-1)^{1-k}\).
There is no additional sign from the regulator scale or the measure.
With physical exterior data, odd hatted loop-momentum terms vanish
by hatted angular reflection. Changing variables in the barred loop
momentum then gives the same parity \((-1)^{1-k}\) under simultaneous
inversion of all exterior momenta with exterior polarizations fixed.
This argument is at the regulated integrand level; it commutes with
the Laurent expansion in \(\epsilon\) and does not assume a local
finite answer or drop an explicit hat numerator.

On the other hand, physical spin-center covariance of the same
amplitude gives \((-1)^{2+k}\) in the undotted row: one minus sign
from each exterior left spinor, and one per vector, with no sign from
the two rigid ghosts. The two parities are opposite for both
\(k=0\) and \(k=1\). This excludes the undotted row in the stated
massless channels, even before possible cancellations among
different diagrams. For the dotted row the spin-center sign is
\((-1)^{1+k}\) and the test does not imply a zero. The proof includes
reducible sewings and needs neither the marked answer nor a
zero-transfer or on-shell restriction.

## Direct finite cross-check with the actual graphs

At each of the two rank-three Euclidean geometries there are eight
new entries (two undotted gluino components, four vector components).
The ordinary upper source graphs, lower source sewings, and bulk
Ward terms were separately generated and integrated with the same
prescription as the dotted entries. Each of the twenty recorded
diagram groups is separately zero in every undotted entry, including
pole, barred finite and explicit hat parts. The two nonzero dotted
rows were not set to zero by any of these tests.

The assembled four-component ordinary tensor at either geometry,
for \(SU(2)\) colors \((1,2,3)\) and in units \(t^2g^3/(4\pi)^2\),
is
\[
 \begin{pmatrix}
 0&0&0&0\\
 0&0&0&0\\
 0&5i/4&5/4&0\\
 -5/4&0&0&-5i/4
 \end{pmatrix}.
\]
The barred and explicit hat parts are respectively \(-2/5\) and
\(7/5\) times this matrix, and the pole is zero. The ordinary **dotted**
comparison is still at the two specified momentum triples (with an
independent variable-family check elsewhere), not arbitrary
kinematics. The unrestricted result here concerns the undotted zero
only.

## Replay

Materialize the pinned calculation as in the
[previous spin-basis note](bmhv-bb-g3-minus-antifield-polarization-basis.md).
The existing dotted and marked receipts can be used for assembly
without recomputation. Then run:

```sh
OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-minus-antifield-polarization-basis.py --undotted --parallel 4
python assemble-bb-g3-ordinary-minus-antifield-full-spin.py
```

[Exact ordinary undotted groups](out/bb-g3-ordinary-minus-antifield-polarization-basis-undotted.json) ·
[Assembled full spin tensor and parity check](out/bb-g3-ordinary-minus-antifield-full-spin.json)
