# Complete four-factor mixed incoming packet

This directly computes the part of the fixed (g^5) probe with **order-three two-curvature source, zero quartic Yang–Mills vertices**, and three ordinary vertices, one of which is the valence-two ghost–gluino mixing. It is a complete four-propagator-factor packet for the two specified linear replacements, not the complete mixed Ward amplitude. The source, physical gluino, and exterior normalizations are the same as in [the lower-topology route audit](open-derivative-g5-mixed-lower-spot-audit.md).

There are three distinct shifts, one occurring twice. The ordinary vertices in the two nonzero orientations are (i) the vector-antifield gauge vertex, ghost–gluino mixing, and gluino–gluon vertex or their reversal; and (ii) the ghost–gluon vertex, ghost–gluino mixing, and gluino–gluon vertex or their reversal. The three additional source legs are exterior vectors. The source partial term is absent at order three: the two curvatures give at most two powers of (g), and the last power comes from the connection in the covariant derivative.

The result is in **literal two-(b) normalization**, in units (g^5/(4\pi)^2), summed over all exterior placements and both orientations at the fixed probe.

| Linear replacement | Exact pole | Finite coefficient |
|---|---:|---:|
| Vector antifield | (0) | (1.488671153666-1.990926915431i) |
| Shifted antighost | (0) | (0.262241102697+2.603256119711i) |
| Sum over these two replacements | (0) | (1.750912256363+0.612329204279i) |

All 84 typed jobs were accounted for. Fourteen nonzero ordered polynomials pass exact reversal and doubled-line soft checks; they reduce to four vector-antifield and three shifted-antighost geometries. The complete scalar-master combinations and raw polynomials are in the [exact replay output](open-derivative-g5-mixed-lower-leading-source.json). Independently integrating every ordered numerator with the doubled Feynman parameter weight reproduces the two signed curvature-source sums within (1.80\times10^{-14}); see the [direct quadrature output](open-derivative-g5-mixed-lower-leading-source-direct.json). The (g^5) five- and six-factor mixed incoming packets, other linear partners, and the remaining Ward sectors are not included.
