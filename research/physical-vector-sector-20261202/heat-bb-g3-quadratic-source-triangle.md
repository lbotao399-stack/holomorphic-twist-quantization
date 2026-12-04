# Physical heat-kernel bb at order-g³: quadratic-source triangle

The insertion is \(\operatorname{tr}(\widehat f_{\rm lin}^2)\).
The other vertices are the full cubic pure-SYM BV vertex of the
physical standard gauge and the quartic gauge action
\(-g^2\sum_{\mu,\nu}\operatorname{tr}([V_\mu,V_\nu]^2)/4\).
The exterior colors are \(E_{01}, E_{10}, E_{00}\) in slot order.
The first exterior slot enters the cubic vertex, while the other
two enter the quartic vertex. The quadratic source has no spectator.

In the forward route use edge momenta \(q,q-b,q-b-c\), where \(b\)
enters the cubic vertex and \(c\) is the total of the two exterior
momenta at the derivative-free quartic vertex. Thus their individual
split is unconstrained and does not enter the loop, and \(b+c\)
need not vanish. The reverse order of the two bulk vertices is
computed independently as a routing check, not added a second time.

| Contraction | Raw field coefficients | Integrated local coefficients |
| --- | ---: | ---: |
| Ordinary | 68 | 32 UV logarithm coefficients |
| Source to cubic, marked | 24 | 24 finite coefficients |
| Cubic to quartic, marked | 8 | 8 finite coefficients |
| Quartic to source, marked | 0 | 0 |
| Sum of the three marked edges | | 24 finite coefficients |

There is no power divergence in any row. The source-to-quartic
mark is identically zero before integration: the only antifield
in the insertion is a gaugino antifield, whereas the quartic
vertex contains only vectors. This argument holds for arbitrary
color. The nonzero ordinary coefficients are unmarked UV
logarithms, not finite unmarked form factors.

For a sign and normalization check, take an ordinary gauge ghost
\(c\) on the exterior cubic slot and \(V_0,V_1\) on the other two
slots, with \(b=(1,0,0,0)\) and the total quartic momentum
\(c=(0,1,0,0)\). In historical \(g^3/(4\pi)^2\) units, the three
marked coefficients are \(1/4+(3/2)\log(3/2),1/2,0\), with sum
\(3/4+(3/2)\log(3/2)\). This is a contribution of one graph family,
not a renormalized Ward coefficient. The symbol \(c\) in the
momentum routing is unrelated to the ghost field \(c\).

The four nonzero internal matrix-color routings were computed with
both bulk orders. Exact reflection checks \(q\mapsto b+c-q\)
agree on 100 raw and 88 integrated coefficient entries. An
independent one-pair Gaussian extraction of the ordinary log,
\((1/8)\Delta_q\) evaluated at \(q=(2b+c)/3\), agrees on all 68
ordinary numerator entries. The archive includes both orientations.
Uncompressed SHA-256:

    e5869f761af5d6c4d4181afc6baed25714e79818197223dd2f195897436a09e8

This completes the second triangle family at order g³, after
the two bubble families and the cubic-source triangle. The
quadratic-source box with three cubic bulk vertices and the
counterterm Ward assembly are still needed before a BMHV comparison.
