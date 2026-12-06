# The two-rigid-ghost minus-antifield Ward row with one vector at order g³

Work in the signed physical Majorana BMHV calculation with
$d=4-2\epsilon$, shifted Feynman gauge, and the same local contracted
source $bb=\kappa(f_{++}+2it\lambda^{\ddagger-},
f_{++}+2it\lambda^{\ddagger-})/16$ as in the
[two-field calculation](bmhv-bb-g2-minus-antifield-ward.md).
The exterior gluino, minus gaugino antifield, and vector have momenta
$p,q,r$, respectively. The source carries $-p-q-r$. The colors in
this order are $(1,2,3)$ in the real $SU(2)$ basis. Each primitive
and sewn color graph reduces to the same three-index adjoint trace
tensor, so this is a nonzero probe of that color coefficient.

## Direct marked graphs

The uncontracted physical result is independent of the exterior
momenta. Removing $t^2g^3/(4\pi)^2$, the matrix of the literal
source (rows: four gluino components; columns: four real Cartesian
vector components) is
$$
\begin{pmatrix}
0&0&0&0\\
0&0&0&0\\
0&5i/4&5/4&0\\
-5/4&0&0&-5i/4
\end{pmatrix}.
$$
It includes the sign converting the one exterior minus antifield
from the signed replay basis to the physical coordinate. In the
replay the normalized curvature factor is $i f_{++}/2+t$ times
its exterior minus antifield coordinate, so the physical coordinate
is the negative of that coordinate. Together with the two-curvature
normalization this gives a factor $+1/4$ in this channel.

The three marked families are the nonlinear hatted equation insertion
with the antifield at the source, the rigid curvature vertex, and the
gauge antifield vertex with the shifted mixing. In the full tensor the
last two are opposite, not independently zero: their matrices have
nonzero entries of magnitude $1/12$ in the literal normalization.
The first family is the surviving matrix above. The shifted-simplex
and Taylor integrations agree on each of the 936 marked Wick
attachments before the sum. A factor $(d-4)^2$ multiplying a one-loop simple UV pole
vanishes in the physical limit and is not kept as a finite term.
The integrated cubic evanescent master defect does not give an
extra primitive source graph in this exterior channel.

## Ordinary sum, without using the marked result as input

Build the linear Ward variation on the three-slot source graphs.
Retain the two spin rows of the varied gluino antifield separately,
including a source spectator of minus spin, a rigid curvature
vertex, and any ordinary gauge-antifield vertices with the necessary
shifted antighost–gluino mixings. The vector-antifield terms include
both its rigid curvature variation and its vector Euler variation.
Also keep the antighost partner and the varied exterior
gluino. Nonlinear classical sewing into lower two-slot source graphs
comes from the quadratic part of the rigid curvature and from the
connection in the Majorana Euler derivative. The auxiliary field does
not provide a primitive two-slot ordinary source graph: it is free
in the physical gauge and its linear connection to a rigid gaugino
antifield is terminal. A candidate nonlinear gauge-ghost-antifield
Euler replacement could emit the exterior gluino and antifield.
The incoming gauge-ghost antifield would have two internal ghost
ends; after the two allowed mixings they are both gluino ends.
To connect them to the two curvature ends of the source requires
two additional gaugino–vector cubic vertices, which exceeds the
$g^2$ budget of the lower source loop.

The ordinary bulk bracket has **two inequivalent cubic sewings**:

- The minus antifield is the tree spectator. The vector and the
  gluino are on the ordinary cubic bulk loop. The ordinary two-point
  rigid form factor also varies the nonlinear curvature in the tree source.
- The vector is the tree spectator. The bulk loop contains the
  exterior minus antifield and gluino. The two channels of the joining
  line are the vector antifield and the Majorana Euler field.
  Each has a rigid-curvature realization and a gauge-antifield realization
  with shifted mixing. In particular a vanishing *marked integrated
  bulk defect* on the minus row does not permit deleting these ordinary
  form factors before sewing.

Omitting the second cubic sewing leaves a nonzero triangle with
virtualities $p^2,q^2,(p+q)^2$ and accompanying logarithms. Its
scalar triangle comes from the bulk loop carrying the minus antifield,
not from a local counterterm.

At $p=(1,0,2,0)$, $q=(0,1,0,1)$, $r=(1,-1,1,0)$, and vector
polarization $(0,1,1,-1)$, choose the first dotted gluino.
Before the exterior-coordinate and curvature conversion, the upper
source, lower source and bulk pole coefficients are respectively
$-12(1+i)$, $16(1+i)$ and $-4(1+i)$. Three box and five triangle
master coefficients, the scale logarithm and five momentum logarithms
cancel independently. The ordinary barred finite piece is $-2(1+i)$
and the explicit evanescent finite piece is $7(1+i)$.
The literal finite result is therefore $5(1+i)/4$, as in the
independent marked calculation. The antighost variation is zero at
this first transverse vector probe only.

At the second probe keep $p,q$ and choose $r=(2,-1,1,2)$,
vector polarization $(1,1,1,1)$, and the second dotted gluino.
All seven nonempty momentum-subset squared norms are distinct, and
$r\cdot V=4$, so the ordinary antighost term is now nonzero and must
be included. Again the pole vanishes. Three boxes, six triangles,
the scale logarithm and all seven independently labelled momentum
logarithms disappear. In the signed replay the ordinary barred
piece is $2(1+i)$ and the explicit finite hat piece is $-7(1+i)$.
Both routes give the literal coefficient $-5(1+i)/4$.
Removing just the vector-spectator bulk bracket would leave,
among other terms, $-10i$ times the triangle with squared
virtualities $(2,5,7)$ in the signed replay. This supplies an
independent control on the two bulk sewings.

No equation of motion is imposed on the exterior gluino or vector.
The ordinary result is checked at the stated probes, **not** yet
proved for unrestricted momenta at this coupling order.

## Replay

Run beside the existing Stage 25/35/36 helpers:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-minus-antifield-upper.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-minus-antifield-upper.py --section lower
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-minus-antifield-upper.py --section marked
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-ordinary-minus-antifield-bulk.py
    OPENBLAS_NUM_THREADS=1 python check-bb-g3-marked-minus-antifield-tensor.py
    python combine-bb-g3-ordinary-minus-antifield.py

For the second projection, pass `--sample 1 --spin 3` to the first
four scripts and to the comparison script. The marked tensor replay
requires no projection arguments.

[Exact comparison](out/bb-g3-minus-antifield-comparison-2.json) ·
[Marked tensor and same-cycle bulk census](out/bb-g3-marked-minus-antifield-tensor.json) ·
[Ordinary upper](out/bb-g3-ordinary-minus-antifield-upper-2.json) ·
[Lower sewings](out/bb-g3-ordinary-minus-antifield-lower-2.json) ·
[Ordinary bulk](out/bb-g3-ordinary-minus-antifield-bulk-2.json)

[Second exact comparison](out/bb-g3-minus-antifield-comparison-3-sample1.json) ·
[Second ordinary upper](out/bb-g3-ordinary-minus-antifield-upper-3-sample1.json) ·
[Second lower](out/bb-g3-ordinary-minus-antifield-lower-3-sample1.json) ·
[Second bulk](out/bb-g3-ordinary-minus-antifield-bulk-3-sample1.json)
