# Point-operator comparison with Li, Liu and Chang

[The assumption at ec86fe6, Appendix B](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L5174-L5213) · [Other endpoint, eq-1-1](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L1983-L1988) · [Component comparison](tests/check_appendix.py) · [Log](tests/appendix.log)

**Theorem for the assumption in Appendix B.** Take formal perturbative point operators modulo the gauge equations on flat four-space, with the off-shell multiplets and couplings of [FULL](FULL.md), zero symmetric cubic gauge trace, and the top antichiral potential matched as in [NORMAL §3](NORMAL.md). In the graded comparison include the coupling weights. There is a choice of renormalized point representatives for which the physical relative complex $V$ in Appendix B is preserved. Its total differential, its induced charge on physical BRST cohomology, and the directly quantized relative word differential of eq-1-1 are chain homotopy equivalent over the loop series, through maps preserving the loop filtration. In particular their obstruction pages agree, including the order at which a class is killed. The map from the direct words to the physical space is [the composite operator map](OPERATORS.md), with the two gauge signs in §2 below.

This compares local complexes. It does not assert equality of arbitrary renormalized products at coincident points, global zero modes, fixed unadjusted minimal-subtraction entries, or the extrapolation of a noninvariant potential to a quantum action.

## 1. The literal relative input

Use the ungauge-fixed minimal variables for $V$. They include antifields, differentiated gauge ghosts and the on-shell resolution. Omit the nonminimal pair and its duals. Impose constant gauge invariance and independence of the bare ghost. At tree level the inclusion into the invariant extended complex of [DESCENT](DESCENT.md) is a chain map for every $\xi^-$. Indeed the bare-ghost part on covariant and connection jets is precisely constant rotation, summed also on the duals. Only differentiated ghosts remain. The extra tree Hamiltonian acts on the nonminimal pair alone.

Here is a prescription if a subtraction does not preserve this literal subspace. First at zero coupling and zero rigid ghost remove the nonminimal pairs and contract the bare ghost against $w$ using the count homotopy of DESCENT §1. This contracts the extended space onto $V$, retaining the whole minimal relative gauge complex on $V$. Apply the perturbation formula of [OPERATORS §2](OPERATORS.md) first in the interactions, then in the chiral rigid ghost. The inclusion $i$ stays literal because the perturbations already preserve it and the homotopy vanishes on it. The rigid geometric inverse is finite at fixed weights since each homotopy followed by a positive rigid insertion lowers ordinary gauge ghost number. Denote the resulting classical contraction by $i,p,h$.

Let $\delta$ be the difference of the extended quantum and classical differentials at variable $\xi^-$. Then
$$
 J=(1+h\delta)^{-1}i,\qquad
 \mathbf D_V=\mathbf D_V^{(0)}+p\delta J,\qquad
 \mathbf D_{\rm ext}J=J\mathbf D_V .
$$
Here $\mathbf D_{\rm ext}$ denotes the **shifted chiral** differential before setting $w=0$. All coefficient maps are local on point jets, of the required weights with the rigid ghost included. Evaluation at $w=0$ intertwines this differential with the ordinary chiral Ward differential. Let $T$ on ordinary point labels agree with $J|_{w=0}$ on $V$ and with the identity on an equivariant graded complement. Its constant loop coefficient is the identity on both spaces, so it is invertible. Thus
$$
 (T^{-1}\mathbf D T)|_V=\mathbf D_V .
$$
If a further prescription change is required, compose $T$ with the tangent of that change in the direction specified in OPERATORS §3. This argument allows contact and descendant labels to mix. It does not require a multiplicative extension of $T$ or that the chosen point splitting commute with differentiation. For unintegrated contacts keep the full test-label prescription in SOURCES.

At degree zero in the rigid ghost the induced map onto ordinary physical BRST classes is an isomorphism by OPERATORS §2. At rigid degree one, differentiation of $T$ adds only a BRST commutator after conjugation by its rigid constant term. Hence the induced map agrees with the physical current. At fixed nonzero ghost, $J$ is a chain homotopy equivalence onto the extended space by perturbation. The inclusion from the holomorphic relative complex into that space after the source flows is a chain homotopy equivalence by OPERATORS §§3–4 and NORMAL §3. This gives the two-sided comparison without taking an absolute complex and setting bare ghosts to zero after a loop operation.

## 2. Direct heat coefficients and signs

In [the other repository's letter conventions](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L150-L183) the map to Paper I on the holomorphic letters is
$$
 (c^A,b_A,\gamma_I,\beta^I)\longmapsto
 (-\mathfrak c^A,-\mathfrak b_A,\gamma_I,\beta^I).
$$
The source's $+\partial_{+\dot a}c^A/2$ and $+f_{++}/4$ then give exactly the physical representatives. Both ends of each gauge contraction change sign. The interaction
$-g C^A{}_{BC} b_Ac^Bc^C/2-ig c^A(t_A)^J{}_I\gamma_J\beta^I+\bar W$
maps to [the retained interaction](../stage42/eft/REDUCTION.md). This identifies the four tree rows including the sign of $\partial^I\bar W$ for a scalar potential.

One can compare the spacetime weights without deforming a complex integration contour. Use the [ordered heat facets of eq-1-7](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L2035-L2059). Change the heat proper time from that source to the exponent $e^{-t_f q_f^2}$, dividing the old time by two. For a saturated graph order the edges as in [PERIOD §3](../stage42/eft/PERIOD.md). With $e=2n+1$ edges, $U$ its degree-$n$ cycle determinant and $N_c$ the signed form numerator with edge $c$ cut, the common momentum factor on that heat facet is
$$
 U^{-2}N_c\,\prod_{\substack{f\ne c\\\mathrm{ordinary\ lines}}}dt_f .
$$
Gaussian fluctuations on the plus symbols vanish. At fixed ratios, the signed cut lemma gives $N_c/t_c=N_f/t_f$ for all $f$. Thus the facet integrands are restrictions of the single projective density
$$
 U^{-2}\frac{N_c}{t_c}\,\iota_{\sum_{\substack{f\\\mathrm{lines}}}t_f\partial_{t_f}}
       (dt_1\wedge\cdots\wedge dt_e).
$$
Orient each chart by the remaining times, with the edge-order sign already included in $N_c$. Its radial weight is $-2n-1+e=0$. Each positive ray meets one lower facet at its smallest time, up to ties of measure zero. For fixed ratios the stationary exponential tends to one. The fraction chart in PERIOD provides a bounded polynomial majorant on the product of simplices after the Jacobian cancellation. This justifies taking the entire lower boundary and then the local limit. The hatted integral assigns shares $t_c\partial_{t_c}\log U/n$ of this same density. They sum to one by homogeneity. Thus one compares the **sum** of cuts, without equating the separate cut weights.

For the normalization, use the [field contraction eq-A-20](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L1685-L1702) and the current-variable operator rule $\lambda_{v,+\dot a}\mapsto-\partial_{v,+\dot a}/2$. The field contraction at a line $(X,Y)$ is $(-1)^{|X|}\mathsf M_{XY}$ in the order of [COEFFICIENTS §2](../stage42/eft/COEFFICIENTS.md). The sign from passing the open slot through the next odd propagator removes $(-1)^{|X|}$ on the rail. The spoke gives the derivative of the tree variation. On an arm the source orders each determinant as tip followed by centre, whereas PERIOD uses centre followed by tip. The $n$ interchanges supply $(-1)^n$. Combining this with the scalar normalization and the paired derivative conversion gives
$$
 (-1)^n(-8\pi^2)^{-n}4^{-n}=(32\pi^2)^{-n}.
$$
Translation of an input and the corresponding derivative of its test give the spoke current, with no further factor. For a derivative on a potential slot, the Euler sign and oriented rail currents are those of EXTENSIONS §3. Labelling cancels the factorial of the vertices in eq-1-1. A chain has its two orientations. With a distinguished potential the unordered arms have fixed direction. This identifies every opened coefficient with the direct higher-bracket differential, including differentiated inputs. The zero-loop case uses the tree bracket directly.

**Field-dependent kinetic functions.** For this more general case use eq-1-1 with its actual integrated density. The scalar-only [printed zero-form rule eq-B-15](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L1633-L1646) omits Euler derivatives of $w_{\dot a}$-dependent potentials. For example put $P=\bar\tau\gamma_1\gamma_2 w_{\dot a}w^{\dot a}$ in a vectorlike Abelian theory. In Paper I coordinates the extra terms include
$$
 \delta Q_0\beta^1=-\tfrac{\bar\tau}{2}\gamma_2
 (\partial_{+\dot+}\mathfrak c)(\partial_{+\dot-}\mathfrak c),\qquad
 \delta Q_0\mathfrak b=-\tfrac{\bar\tau}{2}
 \varepsilon^{\dot a\dot b}\partial_{+\dot a}(\gamma_1\gamma_2)
                                  \partial_{+\dot b}\mathfrak c .
$$
The mixed derivative of $\mathfrak c$ drops by antisymmetry. These terms are already present at tree level. The scalar formula remains valid in its canonical kinetic sector.

## 3. A separate superfield calculation

[check_appendix.py](tests/check_appendix.py) uses the Grassmann expansion and left functional derivative [eq-A-13 and eq-A-16](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L5011-L5037) to compute [eq-2-8](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L4108-L4124) for $SU(2)$, $g=1$. It contracts the ordered colour matrices, expands the two output superfields, inserts the derivative monomials in input order and integrates the three odd variables. Its independent simplex expansion uses the same ordered moment integral as Stage 42, which has its own path checks. The component side uses three adjoint chirals and $i C_{ABC}(\gamma^1)^A(\gamma^2)^B(\gamma^3)^C$. No superfield sample is used to set a component coupling.

The [recorded comparison](tests/appendix.log) has 1,618 open zero-input-derivative rows and twelve differentiated rows through four loops, including vanishing controls. It verifies the signs against four loop orders in the other source. It is an internal computational check.
