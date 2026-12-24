# Ordinary two-gluino BMHV incoming channel: rank bound and hexagon control

This is the intrinsic two-gluino linear incoming amplitude of the open-color operator $(\nabla_{+\dot 1}b)_A b_B-b_A(\nabla_{+\dot 1}b)_B$, with $b_A=-\tfrac14(\bar f_{++,A}+2i\lambda_A^{\ddagger-})$. The external gluino in the first slot is physical and unmodified. Exactly one of the four vector slots is replaced by the linear Majorana variation from its external polarization and momentum; its color moves with that slot. These are ordinary graphs with the two-curvature source, not the whole Ward expression. The source and probe match [the other linear sectors](open-derivative-g5-mixed-complete-finite.md).

## All-topology bound within this channel

Let $p$ be the source coupling order, and let $f,c,q$ count the ordinary gluino–gluon, cubic Yang–Mills and quartic Yang–Mills vertices. The source has two internal vector sockets. The two external gluinos require two distinct gluino–gluon vertices, so $f\geq2$. There are $f-1$ internal gluino propagators carrying one numerator momentum each. The derivative of the two curvatures contributes at most $3-p$ loop momenta; the ordinary cubic Yang–Mills vertices contribute at most $c$. The number of denominator factors is $1+f+c+q$, and $p+f+c+2q=5$. Thus the total loop rank, including any hatted numerator, is at most
$$
3-p+c+(f-1)=2(1+f+c+q)-5.
$$
The ultraviolet logarithmic threshold in four dimensions is one degree higher. All nonempty subsets of the five external momenta have nonzero sum at the pinned Euclidean probe. The ordinary one-particle-irreducible cycles have no repeated shift and no infrared pole there. Consequently the original diagrams have zero ultraviolet pole and no explicit hatted finite term at order five. This does not permit dropping dimensional tensor factors after denominator reduction, or setting the ordinary finite part to zero.

## Hexagon reduction and one direct integral

At highest topology the two curvature legs are linear. The five ordinary vertices are cubic. The gluino–gluon vertices form a consecutive block because the single fermion path joins the two exterior gluinos and the source sockets are vectors. This leaves 40 species-compatible word-placement jobs out of 104. The same code reproduces all 36 nonzero barred routed pentagon polynomials of the archived order-four upper calculation; no order-five hatted shortcut is applied to that archive. An [exterior-axis control](open-derivative-g5-gluino-pair-upper-axes.json) independently contracts the full Wick tensor after expansion at two nonzero sites per replacement slot. All 2,156 nonzero selected coefficients agree exactly with the preprojected contraction.

Of the 120 possible exterior orderings, 118 have a constant affine denominator reduction. The two homogeneous relations are reverse orderings of one geometry. In both, the two exterior colors adjacent to the source are color 1, equal to the open input color $A$. Whatever the orientation of the two source legs, the cubic color factor next to $A$ vanishes by antisymmetry. This exclusion holds at this fixed color probe, not with arbitrary open exterior colors. The [exact routing census](open-derivative-g5-gluino-pair-upper-rank-census.json) computes each relation from integer cofactors.

One routed hexagon with five gluino–gluon vertices and the first vector slot replaced gives
$$
\frac{g^5}{(4\pi)^2}\left(0.0250567740-0.0080269301i\right)
$$
in literal two-$b$ normalization. It has 280 nonzero numerator monomials. Dimensional tensor reduction and an independent direct six-denominator parameter integral differ by $3.35\times 10^{-8}$ in the signed curvature normalization. The [exact sample](open-derivative-g5-gluino-pair-upper-sample.json) and [mesh check](open-derivative-g5-gluino-pair-upper-sample-audit.json) specify its routing and every coefficient. This is one contribution, not the total of even the hexagon family.
