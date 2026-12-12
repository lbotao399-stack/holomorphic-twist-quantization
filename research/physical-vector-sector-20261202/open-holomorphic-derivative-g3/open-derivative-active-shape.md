# Active gluino-momentum contrast for the finite Ward identity

Use the same SU(3) input colors, spin projection, and normalization
as in the [ordinary barred source assembly](open-derivative-barred-ward-assembly.md).
Keep the two vector momenta and their polarizations fixed. Let
$q(s)=q(0)+sp_1=(1,s,2,2s)$ at $s=-1,0,1,2$. The row shear
preserves the Gram determinant 25; all nonempty momentum subset sums
are nonzero. Unlike the prior spectator deformation, the loop
denominators in this deformation move.

Write the third forward difference as
$\mathcal D f=f(2)-3f(1)+3f(0)-f(-1)$.
All local terms in this field sector have degree at most two in $s$,
including the explicit hatted numerators, the marked amplitude and
any admissible finite local contacts. This is a test only of the
nonlocal finite part.

| s | Ordinary barred higher-propagator source part at mu²=1 |
|---:|---:|
| -1 | 1.970538591779 + 4.809983821990 i |
| 0 | -8.323356328050 + 8.003487883944 i |
| 1 | -16.513464392254 + 1.888682000460 i |
| 2 | -24.170872692440 - 5.011553543717 i |

The signed normalization and source routing conventions are identical to the
prior assembly. There are 26 nonzero triangle and box rows per node.
The independent exact source pole agrees at each node; the upper
higher-propagator source pole is $3/2+33i/4$ throughout.
The recorded independent smoothed Duffy integrals agree with the
sector integrals, and the tested change from $\mu^2=1$ to $\mu^2=2$
gives the exact pole times $\log 2$.

The two surviving bubble logarithms have scales
$5(1+s^2)$ and $5(1+(s+1)^2)$, with coefficients
$3s/2-15i/2$ and $9(1+s)/2-3i/4$; the remaining rational
bubble term is $9+12s-33i/2$. Exact prime-log reduction
of their third difference gives
$$
 \mathcal D A_{\rm bubble}
 =\tfrac{21}{2}\log 5-24\log 2+i(6\log 5-27\log 2).
$$
The higher-propagator contrast is
$-1.571087091610+8.522880284746i$ before adding the bubbles.
Thus the **total ordinary source contrast** is
$-1.307521344490-0.535466115768i$.
Both quadratures and the two subtraction scales agree on the contrast.
To obtain a local finite Ward breaking, the independently assembled
bulk/source sewing terms must give the opposite contrast. The source
test does not set or fit any bulk coefficient.

Replay from the Stage 36 work directory with the ordinary
source pole tables:
```sh
python check-open-derivative-active-shape.py out out/open-relative-active-shape
```
