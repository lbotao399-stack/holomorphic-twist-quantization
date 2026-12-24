# Ordinary rigid vector-antifield bulk two-point form factor

Use the same physical Majorana BMHV measure and shifted Feynman
gauge as in the [ordinary gluino self-energy](bmhv-ordinary-gluino-two-point.md).
The exterior vector antifield has momentum \(q\); the exterior
barred gluino has momentum \(-q\). Work at one rigid ghost and
order \(g^2\).

The interaction with the exterior vector antifield is its ordinary
\(g[V_\mu,c]\) gauge coupling. The other two vertices are the
ordinary vector–gluino coupling and the quadratic antighost–gluino
mixing induced by the shift. These are the only vertices in a
one-loop 1PI graph in this channel: the linear rigid vector-antifield
vertex has only one dynamical slot and therefore cannot itself be
on the loop. Likewise, placing the exterior gluino at the quadratic
mixing would leave only one dynamical loop slot there. The ghost,
vector, and gluino propagators form a ring; the ghost and gluino next
to the quadratic mixing carry the same route. The two ordered rings
are retained in the replay, using the vector-antifield sign already
fixed in the Stage 36 library.

Let \(P(q)\) be its barred residue, stripping the common rigid ghost
and \(g^2/(4\pi)^2\). The residue is
\[
 F_{Axy}F_{Bxy}\left(
 -\bar\lambda_{B\dot1}\,V^{\ddagger A}_{-\dot2}
 +\bar\lambda_{B\dot2}\,V^{\ddagger A}_{-\dot1}\right)
\]
in the ordered antifield-then-gluino convention, with the Cartesian
antifield represented by the spin coordinates of the replay. Each
orientation gives half of this tensor. Its hatted counterpart has
no pole and contributes \(-P(q)/4\) per orientation.

The mixing derivative and the internal gluino numerator have the
same momentum, so their contracted barred product contains
\(\bar\ell^2\), and the hatted product contains \(\hat\ell^2\), with
the same common coefficient. The barred loop scalar is therefore
\(\bar\ell^2/[(\ell^2)^2(\ell+q)^2]\) in a routing with the repeated
denominator at zero shift. In the parameter with weight \(2x\,dx\),
the variance is \(x(1-x)q^2\). The rank-two shifted barred numerator
gives the usual pole and \(\log(\mu^2/q^2)+2\) relative to the pole.
The rank-zero numerator is proportional to \((1-x)^2q^2\); its
inverse-variance term contributes an extra \(+1/2\) relative to the pole.
This cancels the explicit hatted \(-1/2\) measured separately by the
Wick replay. Equivalently the full \(d\)-dimensional numerator
\(\bar\ell^2+\hat\ell^2\) cancels one repeated propagator before
integration, yielding the scalar bubble. The final form factor is
\[
 P(q)\left[\frac{1}{\epsilon}+\log\frac{\mu^2}{q^2}+2\right].
\]
Unlike the gluino kinetic form factor, the constant here is \(2\),
not \(1\). Both quadratic results are bulk 1PI tensors before sewing
to the tree source; neither determines the cubic bulk Ward partners.

Replay from the Stage 36 working directory:
```sh
python check-bmhv-ordinary-rigid-vector-antifield-two-point.py
```
