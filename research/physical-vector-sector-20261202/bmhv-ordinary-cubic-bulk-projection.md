# Direct ordinary cubic bulk amplitudes on the active SU(3) probe

Use the physical shifted Feynman-gauge BMHV rules for the Majorana
spinor. The cubic bulk vertex has ordered momenta
$(-q-p_1,q,p_1)$ and colors $(T_3,T_2,T_1)$, with
$q=(1,s,2,2s)$, $p_1=(0,1,0,2)$, $s=-1,0,1,2$ and $V_1=p_1$.
The second slot in either amplitude is a barred gluino in its first
dotted spin component. In the first bulk amplitude the first slot
is the minus gluino. In the second amplitude it is a vector
antifield, polarized by the linear curvature covector at $q+p_1$
from the tree source. Loop momenta of the bulk graph obey momentum
conservation; the spectator is absent from this bulk graph and the
eventual sewing need not set the full source transfer to zero.

The first amplitude has the ordinary two-gluino/one-vector vertices.
The two families are the three gauge–gluino vertices, and two
gauge–gluino vertices with one Yang–Mills cubic vertex. Untagged
bulk loops divide the sum of all tagged rotations by three, with the
orientation weight already included in the ring engine. The second
amplitude has a unique vector-antifield gauge interaction, with one
quadratic shifted-gauge antighost–gluino mixing and two ordinary
cubic interactions. Its three nonzero families are shown below.
There is no tagging division for the unique antifield insertion.
Repeated propagator factors are kept in the shifted-gauge graphs.

The two-gluino/one-vector vertex strips $g^3/(4\pi)^2$; the
vector-antifield vertex strips the rigid ghost as well. The table
shows the $s=0$ check before forming any BV source bracket. The
finite barred column is at $\mu^2=1$.

| Bulk form factor and ordinary interactions | Pole | Barred finite | Explicit hatted finite |
|---|---:|---:|---:|
| Two gluinos and vector: three gauge–gluino vertices | -3i/2 | 2.079441542 - 1.046122361 i | +3i |
| Two gluinos and vector: two gauge–gluino and one Yang–Mills cubic | -9i/2 | 1.708176012 + 2.423896936 i | +3i |
| Vector antifield: two gauge–gluino vertices | 0 | -1.024905607 - 2.220628815 i | 0 |
| Vector antifield: gauge–gluino and Yang–Mills cubic | 0 | 1.968061883 + 0.783494369 i | 0 |
| Vector antifield: gauge–gluino and ghost–gluon | 0 | 3.787617553 + 1.893808777 i | 0 |

All five poles and hatted terms remain the displayed values at all
four nodes. In particular all three projected vector-antifield
families have zero residue but nonzero finite form factors.
The direct unexpanded numerator integration independently reproduces
each graph-family pole from the local Taylor engine. The finite
values include all convergent radial terms, are checked by two
distinct quadratures, and satisfy the independent scale-shift
check. The hatted local terms are recorded separately.

The complete numerical transcript supplies all four nodes needed
for the active deformation. These are projected cubic 1PI **bulk
amplitudes**, not the O-dependent Ward bracket. In particular
differentiation with respect to the odd gluino field and the vector
antifield must follow the source's graded and ordered conventions.
The brute-force replay does not use the [active source
contrast](open-holomorphic-derivative-g3/open-derivative-active-shape.md)
to determine any coefficient.

Replay from the Stage 36 work directory:
```sh
python check-bmhv-ordinary-cubic-bulk-projection.py
```
