# Ordinary finite BMHV bubble with two exterior minus gaugino antifields

Use the [contracted source](bmhv-bb-full-renormalized.md)
\(bb=\kappa(f_{++}+2it\lambda^{\ddagger-},f_{++}+2it\lambda^{\ddagger-})/16\)
in the pinned shifted Feynman gauge with \(d=4-2\epsilon\).
Let \(p,q\) be the two independent barred incoming antifield momenta
with \(p^2,q^2>0\) in Euclidean signature. This note computes the
ordinary projected \(\overline{\mathrm{MS}}\)-subtracted 1PI form
factor, not a marked \(s_1(bb)\) contact term.

## All-momentum zero of the two-terminal triangle

The rigid action vertex with one exterior minus gaugino antifield
contains \(it\,g\,\kappa(\lambda^{\ddagger-},
[V_{-\dot1},V_{-\dot2}])\) before the action expansion sign.
For two hatted Lorentz indices the four-dimensional spin factor in
the commutator is the identity, since each hatted Clifford generator
carries a factor of \(\gamma_5\). It cannot map the fixed chiral
spinor into the minus row. For one hatted index the four-dimensional
factor is proportional to a barred gamma times \(\gamma_5\);
it changes chirality and also has zero minus-row projection.
Thus the terminal is entirely barred. In the barred Cartesian
metric every \(V_{-\dot a}V_{-\dot b}\) contraction vanishes.
With two such vertices on a triangle there must be one such edge,
so its entire integrand is zero, not only its UV residue.
The source made entirely of antifields has no contracting leg.
There are no species conversions on this ring for the reasons
given in [the incoming pole calculation](bmhv-bb-antifield-incoming-poles.md).

## Finite bubble at independent transfer

The surviving bubble joins the nonlinear part of
\(4it\,\kappa(\lambda^{\ddagger-},f_{++})/16\)
to the rigid terminal above. The two crossed dotted vector
contractions give \(-4\) and the corresponding crossed color factor
is \(-C_{\rm adj}\kappa\). Using the insertion coefficient \(it g/4\)
and the bulk vertex after the Euclidean action expansion,
\(-it g\), gives the bubble coefficient \(+t^2g^2 C_{\rm adj}\kappa\).
Compare with the tree source coefficient \(-t^2\kappa/4\).
The two ways to assign the antifields to source and bulk therefore
give equal weights, with scalar bubbles evaluated at \(p\) and \(q\),
respectively. The same weights can be read independently from
the two separately stored graph amplitudes in the exact pole replay.

In conventional dimensional regularization notation the scalar bubble is
\[
 I(P)=\frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
 \Gamma(\epsilon)\int_0^1 [x(1-x)P^2]^{-\epsilon}\,\mathrm dx.
\]
Since \(\int_0^1-\log[x(1-x)]\,\mathrm dx=2\), its finite
\(\overline{\mathrm{MS}}\) remainder is
\([2-\log(P^2/\mu^2)]/(4\pi)^2\). The original bare bubble
divided by the polarized tree coefficient is
\(-4g^2C_{\rm adj}[I(p)+I(q)]/2\). The finite ratio is therefore
\[
 \boxed{\displaystyle
 -\frac{2g^2 C_{\rm adj}}{(4\pi)^2}
 \left[4-\log(p^2/\mu^2)-\log(q^2/\mu^2)\right].}
\]
No numerator momentum or angular factor depends on \(d\) in the
surviving graph; in this ordinary row there is no hatted
numerator times the UV pole. The finite logarithms are part of the
ordinary form factor, not a finite local source redefinition.
They do not settle the marked Ward variation or the bulk bridges.

The companion checker validates the spin identity and dotted metric
exactly, tests each of the two stored pole assignments separately
for \(SU(2)\) and \(SU(3)\), and integrates two unequal-scale
examples numerically as controls on the finite constant and logarithms.
Run it with the existing exact color helper and the pinned
[bubble record](bmhv-bb-antifield-pole-data/bb-two-antifield-ordinary-pole.json):

```sh
dir=research/physical-vector-sector-20261202
node "$dir/check-bmhv-bb-two-antifield-finite.js" "$dir/replay-bmhv-bb-stage36-exact.js" "$dir/bmhv-bb-antifield-pole-data/bb-two-antifield-ordinary-pole.json"
```
