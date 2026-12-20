# Stage 44. Two-loop ghost, curvature, gaugino and antifield coefficients in BMHV

[Graph proof](FORESTS.md) · [Change of spin frame](FRAME.md) · [Replay](check.py) · [Physical projection](../stage43/OPERATORS.md) · [Score](../SCORE.md)

**Domain.** Pure four-dimensional $\mathcal N=1$ super Yang–Mills, Lorenz–Feynman gauge, $d=4-2\epsilon$. Compute the three-to-two, order-$g^3$ part of $s_2$ tested on the holomorphic letters of [Paper I](../papers/I_dr_axiomatic/sections/s03_definitions.tex#L162-L178). The internal propagators are those of the untwisted theory. The coefficient is taken after subtracting proper poles and the lower Ward insertions of [Stage 26](../stage26/twoloop/README.md). Independent finite source changes are treated in [Stage 43](../stage43/CONTACTS.md).

## 1. Ordered segment

In Paper I write $\mathfrak c$ for the gauge ghost and $\widetilde f=f_{++}+2i\kappa^{-1}\lambda^{\ddagger-}$ for the curvature with the dual of $\lambda_-$, raising the colour slot by the invariant metric. Here $b,c$ are the **momenta** of the first and second outputs restricted to their plus components. Write $\epsilon(b,c)=b_{+\dot a}c_+{}^{\dot a}$. For a polynomial $P$ in the three ordered input derivatives, each row of the table has the same planar multiplier
$$
 g^3\left(\frac{N}{16\pi^2}\right)^2\epsilon(b,c)^2
 \int_{R_2}d^2\alpha\,d^2\beta\
 P\big(i(\alpha_0 b+\beta_0 c),i(\alpha_1 b+\beta_1 c),i(\alpha_2 b+\beta_2 c)\big).
$$
Here $N$ is the fundamental dimension for $\mathfrak{su}_N$. In $R_2$ both triples are positive unit simplex coordinates in decreasing order of $\alpha_i/\beta_i$, with the last coordinates eliminated. The [open-colour rule](FORESTS.md#2-open-colour-coefficients) does not require a planar limit.

| Input | Outputs, left momentum first |
|---|---|
| $\mathfrak c\,\widetilde f\,\widetilde f$, $\widetilde f\,\mathfrak c\,\widetilde f$, $\widetilde f\,\widetilde f\,\mathfrak c$ | $\mathfrak c\,\mathfrak c$ |
| $\widetilde f\,\widetilde f\,\widetilde f$ | $\mathfrak c\,\widetilde f-\widetilde f\,\mathfrak c$ |

For the reversed output in the second row the first momentum still belongs to the left output. Thus the input moment polynomial uses that left momentum in the $\alpha$ terms. For a physical $\bar\lambda_{\dot a}$ replacing the ghost in input slot $i$, insert $-i(\alpha_i b+\beta_i c)_{+\dot a}/2$ in the integrand. This last statement follows from **independent physical input** Wick contractions. Further symmetrized derivatives act in the displayed slots. The calculation includes the extra connections at the input in this projection.

At $P=1$ the domain volume is $1/(2!^2\,3!)=1/24$. For the gaugino and two curvatures the three vector moments, stripping $-i/2$, are
$$
 \frac{3b+c}{144},\qquad \frac{b+c}{72},\qquad\frac{b+3c}{144}.
$$
The physical output of a differentiated ghost is obtained by the substitution in [OPERATORS §3](../stage43/OPERATORS.md). The bare ghost rows themselves are absolute BV rows. The calculation does not equate an uncorrected bare input with its quantum representative.

## 2. Reproduction

From the repository root with Python 3.13.2, NumPy 2.2.6 and SymPy 1.14.0 the command is

~~~sh
python3 stage44/check.py
~~~

Each assertion runs in a fresh process. The runner compares stdout with the committed files.

| Calculation | Script | Output |
|---|---|---|
| All six open-colour polynomials, all plus and minus powers, hatted pairs, physical input, longitudinal control | [check_symbolic.py](ghost/check_symbolic.py) | [symbolic.log](ghost/symbolic.log) |
| Independent mass rearrangement, proper counterterms, all three ghost sites, gluon and dual channels, 156 entries including one-loop controls | [check_forest.py](ghost/check_forest.py) | [forest.log](ghost/forest.log) |
| Both physical gaugino components, six colour orders, 216 entries | [check_gaugino.py](ghost/check_gaugino.py) | [gaugino.log](ghost/gaugino.log) |
| One, two and three additional plus connections, 16,084 contractions | [check_connections.py](ghost/check_connections.py) | [connections.log](ghost/connections.log) |
| Colour basis, cycle equations, Jacobian and triangle restrictions | [check_geometry.py](ghost/check_geometry.py) | [geometry.log](ghost/geometry.log) |
| Spin, ghost, antifield and normalization translation | [check_conversion.py](ghost/check_conversion.py) | [conversion.log](ghost/conversion.log) |

The moment comparison imports [period.py](../stage42/eft/period.py) only on the expected side. The symbolic numerator test uses no fan integral. The calculation is separate from the general Ward argument in [Paper I](../papers/I_dr_axiomatic/sections/s12b_fan.tex).

**Score.** E4 increases from 1.5 to 2. The additional half point is for the two-loop ghost words and symbolic momentum dependence, with the dual component checked separately. This is a projected coefficient. The full unprojected differential in a specified finite scheme also requires the complementary columns of [OPERATORS §4](../stage43/OPERATORS.md).
