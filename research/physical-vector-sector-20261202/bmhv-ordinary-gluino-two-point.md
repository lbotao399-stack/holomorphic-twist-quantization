# Ordinary Majorana bulk two-point form factor

This is the ordinary untwisted BMHV gluino self-energy, not a marked
bulk-defect amplitude. The momenta of the two external Majorana slots
are \(q,-q\). The gauge is the pinned shifted Feynman gauge, and
the ordinary bulk has no supersymmetry-ghost insertion in this
two-point graph. Use the stage rules with weight \(e^S\) and
\(d=4-2\epsilon\).

Let \(P(q)\) denote the actual barred pole residue, including its
external spinors and color word. The replay gives, before the
overall \(g^2/(4\pi)^2\) factor, the following tensor multiplied
by the engine color word \(F_{Axy}F_{Bxy}\):
\[
 -\bar\lambda_{0\dot1}\lambda_{1-}q_{+\dot2}
 +\bar\lambda_{0\dot1}\lambda_{1+}q_{-\dot2}
 +\bar\lambda_{0\dot2}\lambda_{1-}q_{+\dot1}
 -\bar\lambda_{0\dot2}\lambda_{1+}q_{-\dot1},
\]
plus the exchange of the two external spinor labels in the
ordered coefficient, at the same displayed \(q\).
Here the subscripts 0 and 1 label the two external slots.
The numerator bookkeeping treats external polarizations as
commuting test vectors after it has evaluated the Wick signs;
the exchanged polynomial does not assert symmetric Grassmann fields.

There is one internal vector and one internal Majorana propagator.
The two identical ordinary interaction insertions have the relative
expansion weight \(1/2!\) compared with a tagged source-like
insertion. Each of the two exterior placement records contributes
half the barred residue. There are two nonzero hatted-vector
placement records with no pole, each contributing \(-P(q)/2\)
to the finite term. Mixed barred/hatted vectors cannot propagate
between the vertices. A single unpaired hatted loop momentum
integrates to zero. The hatted-vector relative factor follows
independently from the physical Clifford contraction
\(\bar\gamma^\mu\bar{\not\ell}\bar\gamma_\mu=-2\bar{\not\ell}\)
versus
\(\hat\gamma^\mu\bar{\not\ell}\hat\gamma_\mu=-(d-4)\bar{\not\ell}\).
Thus the hatted-to-barred multiplier at the residue is
\((d-4)/2=-\epsilon\).

After combining the two equal-power propagators the shifted
numerator is of loop rank zero; the remaining parameter weight is
\(x\) or \(1-x\). For either placement its normalized average of
\(-\log[x(1-x)]\) is 2. Consequently the complete bulk graph
through the finite term is
\[
 P(q)\left[\frac1\epsilon+\log\frac{\mu^2}{q^2}+1\right]
\]
with the same overall loop factor. The last constant is \(2-1\):
the second contribution would be lost by imposing four dimensions
before the numerator is contracted. This is the bare two-point
result in the fixed \(\overline{\mathrm{MS}}\) measure, or equivalently
the displayed finite coefficient after removing the pole. It
does not include optional finite restoration, and it has not
been sewn into the open-derivative source Ward difference. The
rigid vector-antifield and cubic bulk partners remain necessary.

Run from the Stage 36 work directory:
```sh
python check-bmhv-ordinary-gluino-two-point.py
```
