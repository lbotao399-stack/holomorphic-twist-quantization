# The rigid-degree-two auxiliary-antifield bulk core vanishes

Work in the projected physical Majorana BMHV Lorenz–Feynman convention,
on the same chiral ray \(\xi=t(-1,0,0,0)^T\) as the
[plus-antifield restoration](bmhv-bb-xi2-plus-antifield-restoration.md).
This calculation concerns the integrated bulk master-equation defect
with a physical exterior auxiliary antifield \(D^\ddagger\), not the
primitive marked two-\(b\) insertion. The auxiliary antifield is odd
and is not propagated. The propagating lines throughout are the
ordinary BMHV lines.

## Insertions and census

In the Stage 25 \(e^{S/\hbar}\) convention the rigid variations relevant
here are \(sV_M=i\bar\xi\gamma_M\lambda\) and
\(sD=-\bar\xi\gamma_5\gamma^M\nabla_M\lambda\).
The derivative terms in \(s^2D\) reduce by the Bianchi identity to a
vector bilinear on the constant spinor, or to the same type of bilinear
multiplying \(\nabla D\). The bilinears \(\bar\xi\gamma^M\xi\) and
\(\bar\xi\gamma_5\gamma^M\xi\) vanish on this ray: a barred gamma flips
chirality and a hatted gamma gives a four-component antisymmetric
charge-conjugation pairing. The direct defect is the connection variation
\[
-i g F_{ABC}
 (\bar\xi\gamma^M\lambda^B)
 (\bar\xi\gamma_5\gamma_M\lambda^C)D^{\ddagger A}.
\]
The barred part vanishes as a tensor even before using color
antisymmetry: the four coefficients
\(\bar\xi\bar\gamma^\mu\) form a null-plane spinor map, and the
contraction of its two copies is zero. The replay verifies all 16
spinor entries. The hatted part has one separately attached
\(\Gamma^m\) on each spinor chain and does not vanish by the same
barred identity.

At rigid degree two, a local bulk term containing \(D^\ddagger\)
has ordinary ghost number \(-1\), dimension five, and left weight
\(-1\) after removing \(t^2\). Here \(D^\ddagger\) has dimension
two and weight zero. A ghost-free pure-vector term needs three
factors of vector or derivative type, which have half-integral
total left weight, not \(-1\); this nevertheless leaves three
diagram families worth checking directly. A single auxiliary
field with one vector or derivative cannot reach weight \(-1\).
Adding another negative-ghost slot and any compensating ordinary
ghosts leaves at most one dimension and cannot reach weight
\(-1\) either. Thus the only remaining local field packet is
\(D^\ddagger\lambda\lambda\).

A primitive cycle containing the direct defect exits that
insertion along two fermion edges. With exterior vectors alone
the cycle contains only ordinary \(V\lambda\lambda\) vertices.
For two exterior gauginos it contains two such vertices
connected to each other by a vector line. There is also a
second family at the same cubic coupling order: the rigid-degree-one
cubic three-gaugino defect, the rigid vertex
\(-gD^{\ddagger A}F_{ABC}V_M^B\bar\xi\gamma_5\gamma^M\lambda^C\),
and one ordinary \(V\lambda\lambda\) vertex. It is included
in both orders around the cycle, including both allowed
barred and hatted routings. The linear
\(D^\ddagger\partial\lambda\) vertex is a one-line attachment
to the already treated degree-one bulk core, not a primitive
cycle. The \(D^\ddagger[c,D]\) vertex would require an
interacting auxiliary-field line, which is absent. The
single-vertex tadpole has zero color \(F_{Aij}\delta^{ij}\).

## Direct calculation

All of the following have zero ordinary UV pole and zero finite
evanescent contribution. The counts are ordered Wick attachments
after exterior species and physical-hat filtering, before loop
integration or color summation.

| Physical exterior packet | Primitive family | Coupling order | Attachments |
|---|---|---:|---:|
| \(D^\ddagger,V\) | Direct defect, one ordinary gaugino–vector vertex | \(g^2\) | 4 |
| \(D^\ddagger,V,V\) | Direct defect, two ordinary gaugino–vector vertices | \(g^3\) | 16 |
| \(D^\ddagger,V,V,V\) | Direct defect, three ordinary gaugino–vector vertices | \(g^4\) | 96 |
| \(D^\ddagger,\lambda,\lambda\) | Direct defect, two ordinary gaugino–vector vertices | \(g^3\) | 32 |
| \(D^\ddagger,\lambda,\lambda\) | Cubic defect, rigid auxiliary vertex, ordinary gaugino–vector vertex | \(g^3\) | 96 |
| \(D^\ddagger,\lambda,\lambda\) | Same mixed family, reverse order | \(g^3\) | 96 |

An external-momentum Taylor residue and an independently
shifted Feynman-simplex residue agree on every attachment and
exterior spin/color tensor coefficient, after exact Gaussian-rational
recognition. The zero occurs per attachment after Lorentz contraction
and UV integration, not only in the color-summed operator. As a
nonphysical negative control, reversing the chirality of just one
constant spinor in the direct hatted tensor gives nonzero residues
in all 32 two-gaugino attachments. Both integration routes recover
this control; it tests that the auxiliary slot and its hatted
fermion chains are actually traversed.

No auxiliary-antifield restoring counterterm is needed on this
physical chiral ray at this rigid degree. The graph check does not
use the form of the proposed plus-antifield counterterm as input
and says nothing about the finite primitive source-partner subtraction
for \(s_1(bb)\), about other rigid rays, or about imposing the
equations of motion on the external fields.

[Replay](replay-bmhv-xi2-auxiliary-antifield.py) and
[graph receipt](bmhv-xi2-auxiliary-antifield-receipt.json).
