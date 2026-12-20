# Point-operator coefficients in four-dimensional supergravity

[Physical normalization](PAIRING.md) · [Restoring vertex](TRIANGLE.md) · [Engine](fans.py) · [Composition tests](check_fans.log) · [Page calculation](PAGES.md)

## 1. Coefficients from the four cubic tensors

Use the plus jets of the four bottom fields $c,h,b,n$ in [PARENT §1](PARENT.md#1-explicit-holomorphic-theory). The linear arrows and the undifferentiated tree variation are precisely those equations with the Dolbeault term removed. At order $L>0$ the following computation gives the coefficient of $(\hbar/(16\pi^2 M_{\rm Pl}^2))^L$ in the insertion differential. The unshifted physical source is transported as in [QUANTUM §4](QUANTUM.md#4-composite-operators-in-every-degree). The coefficients here refer to that matched basis.

Use the four ordered monomials in the cubic action, stripping $M_{\rm Pl}^2$ and the explicit loop factor of the last two:
$$
 \begin{aligned}
 &-c^{\dot\alpha}\partial_{\dot\alpha}c^{\dot\beta}b_{\dot\beta},
 \qquad c^{\dot\alpha}\partial_{\dot\alpha}h\,n,\\
 &\tfrac7{16}h\,\varepsilon^{\dot\alpha\dot\beta}
       (\partial_{\dot\alpha}J_{\dot\gamma}{}^{\dot\delta})
       (\partial_{\dot\beta}J_{\dot\delta}{}^{\dot\gamma}),
 \qquad \tfrac1{16}h\,\varepsilon^{\dot\alpha\dot\beta}
       (\partial_{\dot\alpha}\operatorname{tr}J)
       (\partial_{\dot\beta}\operatorname{tr}J).
 \end{aligned}
$$
Here $J_{\dot\gamma}{}^{\dot\delta}=\partial_{\dot\gamma}c^{\dot\delta}$. For $m$ selected slots the graph has $m$ spokes from the operator to distinct vertices, and $m-1$ rails forming a path through them. Use either $m=L+1$ with only the first line of vertices, or $m=L$ with one vertex from the second line. A single second-line vertex at $L=1$ acts by the classical bracket of that restoring term.

Indeed, the equality case of [TRIANGLE §1](TRIANGLE.md#1-the-only-bulk-cut) for a rooted graph with $m$ cubic vertices has $2m-1$ internal lines. The number of spokes is at most $m$ by the parallel-edge identity. Fewer than $m$ leave at most one output. The stationary plus currents then span at most one direction. In the difference-form space the ordinary lines span at most $m$ directions and the cut adds at most one more, insufficient for $2m$ when $m>1$. At $m=1$ connectivity forces a spoke. Thus the two free outputs remain. Each vertex has rail degree at most two. A disjoint rail cycle would have no free output and zero currents on its whole grounded component. The rails therefore form a single path. They require at least $m-1$ dual slots among the vertices. This excludes a second restoring vertex. The remaining $m-1$ or $m$ pairings must start at dual slots of the operator. Thus a word with $r$ dual slots lands in dual count $r-L$ and vanishes for $L>r$. The factor from $m$ classical vertices and $2m-1$ mixed Gaussian or contact lines is $M_{\rm Pl}^{-2(m-1)}$. The restoring vertex adds one further $M_{\rm Pl}^{-2}$ in the second case. A proper lower cut followed by uncut lines cannot saturate the exterior bound, as in [Stage 42 §2](../stage42/eft/REDUCTION.md#2-why-opening-gives-exactly-one-spoke-per-vertex). This includes derivatives of rails and insertions.

## 2. Momentum rule including every differentiated internal slot

Put $p,q$ at the left and right outputs. In path order $i=0,\ldots,m-1$ the spoke and rail momenta are
$$
 r_i=\alpha_i p+\beta_i q,\qquad
 u_i=-p+\sum_{\substack{0\le j<i\\\mathrm{preceding\ spokes}}}r_j,
 \qquad u_0=-p,\quad u_m=q.
$$
At vertex $i$ use $-r_i,-u_i,u_{i+1}$ on spoke, left and right, respectively. At the operator use $r_i$. Evaluate each derivative on its own momentum, including those on paired slots of the cubic tensor. These substitutions implement conservation and preserve external total derivatives.

Write $p\wedge q=p_{\dot\alpha}\varepsilon^{\dot\alpha\dot\beta}q_{\dot\beta}$. The moment after the cut sum is $(p\wedge q)^{m-1}$ times the integral over the two positive simplices of total one, with the ratios $\alpha_i/\beta_i$ in decreasing path order. This follows directly from [Stage 42 §3](../stage42/eft/PERIOD.md#3-every-line-cut-including-the-central-spoke) with one arm and one unpaired left output. In that notation replace the old right fractions by the total right coefficients of each spoke. They are $\beta_0=\alpha_0\beta_{10}$ and $\beta_i=\alpha_i\beta_{10}+\beta_{1i}$ for $i>0$. The Jacobian $\alpha_0$ absorbs the central measure. The positive arm fractions require precisely that the first ratio be largest. The subsequent inequalities are unchanged. The physical open lines here are those in [TRIANGLE §2](TRIANGLE.md#2-line-and-sign-calculation), so the factor per loop is $1/(16\pi^2)$ with the displayed Planck factor.

For a monomial with powers $a_i,b_i$ of $\alpha_i,\beta_i$, start with the constant polynomial $1$ and, from the last position to the first, replace the current polynomial $f$ by
$$
 (a_i+b_i+1)!\int_0^x t^{a_i}(1-t)^{b_i}f(t)\,dt .
$$
Evaluate the final polynomial at one and divide by
$$
 \left(m-1+\sum_{\substack{i\\\mathrm{spokes}}}a_i\right)!
 \left(m-1+\sum_{\substack{i\\\mathrm{spokes}}}b_i\right)! .
$$
The proof by independent radial integrals is in [Stage 42 §4](../stage42/eft/PERIOD.md#4-exact-derivatives-of-every-order). The exponent of the ordered factor is fixed by the resistance problem, independently of which vertex arose as a counterterm.

## 3. Wick signs

Sum over ordered selections without replacement and divide by two for reversing the path, including reversal of its two free legs when $m=1$. Move selected letters to the front in selection order, leaving the other letters in their original order on the right. Use their Koszul sign. At each vertex assign its three ordered occurrences bijectively to spoke, left and right, respecting $(c,b)$ and $(h,n)$ across each edge. Distinct identical occurrences are still separate.

After summing cuts use the coefficient of the first spoke cut to fix the overall sign. The proportionality of all cut numerators follows by contraction with the raised vertex potentials as in [Stage 42 §3](../stage42/eft/PERIOD.md#3-every-line-cut-including-the-central-spoke). The ordered exterior product formula in [TRIANGLE §2](TRIANGLE.md#2-line-and-sign-calculation) incorporates the sign of moving the odd contact. At the first vertex take exterior components $12,0,0$ on spoke, left and right. At each later vertex take $1,2,0$. The reversed choice $2,1,0$ supplies the second term of the determinant $r_i\wedge u_i$. It is already in the moment of §2. Move the exterior generators to the left of their vertex in its original monomial order, and permute the remaining coefficients to spoke, left and right. A field of bottom parity $t$ in exterior order $j$ has coefficient parity $t-j$ modulo two.

Start with the selected inputs followed by these vertices. Move the first root-spoke pair first, then each successive root-spoke and previous-right to next-left pair, and finally the two free outputs. Multiply the Koszul sign by the contact $-1$, by $(-1)^{m+1}$ from the exponential with one source, and by $(-1)^t$ on each ordinary edge whose first slot has parity $t$ at degree zero. The last sign follows on reversing either ordered pair in [TRIANGLE §2](TRIANGLE.md#2-line-and-sign-calculation) and reversing its momentum. The result is implemented by the functions named permutations_of_vertex and wick in [fans.py](fans.py). Reinsert the spectators before sorting the output.

For checks, on $(b_{\dot1})^{L+1}$ the following indicated two-field coefficients are
$$
 \begin{array}{c|c|r}
 L&\text{output}&\text{coefficient}\\ \hline
 1&(\partial_{\dot2}b_{\dot1})(\partial_{\dot1}^3 c^{\dot1})&1\\
 2&(\partial_{\dot1}\partial_{\dot2}^{\,2} b_{\dot1})
              (\partial_{\dot1}^{\,4}c^{\dot1})&1/60\\
 3&(\partial_{\dot1}\partial_{\dot2}^{\,3} b_{\dot1})
              (\partial_{\dot1}^{\,6}c^{\dot1})&-19/6300
 \end{array}
$$
The [composition tests](check_fans.log) compare every one-vertex tensor with the independently implemented variation in [jets.py](jets.py). Removing the restoring vertex gives eleven nonzero terms in the order-one square on each $b$ component. Restoring it cancels all eleven. The checks also include both ordered two-slot compositions and three-loop mixed terms.
