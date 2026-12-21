# Stage 73. Covariant curvature pairs through the last allowed power of the gauge coupling

[Polynomial reduction](powers.py) · [Integer graph contraction](integrand.py) · [Simplex integrals](moments.py) · [Two finite pairs](cubic.py) · [Connection product](product_rule.py) · [Test](check.py)

## 1. Statement

Use pure four-dimensional $\mathcal N=1$ super Yang–Mills, [the BMHV action](../stage25/model.py), weight $e^{S/\hbar}$ in Lorenz–Feynman gauge and the [source and index convention of Stage 72](../stage72/README.md). Use the component linear in the commuting supersymmetry ghost. Evaluate at zero gauge ghost and zero antifields **after** varying the completed curvature $\widetilde f$. All momenta are independent. Work in the two-site part, subtracting the variations of the single letters.

For $X\in\{A,B\}$ denoting the differentiated input, use the Stage 72 lifts and finite pair prescription with the cubic terms below. In the engine units of Stage 72, modulo the gaugino equation $E=\nabla_{\dot a}\bar\lambda^{\dot a}$ and covariant variations on the open indices, the one-loop result is
$$
\begin{aligned}
 [s_1'((\partial_{\dot b}\widetilde f)_A\,\widetilde f_B)]_{\rm two\ sites}
   &=\mathrm{lift}_A-g[V_{\dot b},\mathrm{lift}_0]_{A\ {\rm slot}},\\
 [s_1'(\widetilde f_A\,(\partial_{\dot b}\widetilde f)_B)]_{\rm two\ sites}
   &=\mathrm{lift}_B-g[V_{\dot b},\mathrm{lift}_0]_{B\ {\rm slot}},\\
 [s_1'((\nabla_{\dot b}\widetilde f)_A\,\widetilde f_B)]_{\rm two\ sites}
   &=\mathrm{lift}_A,\\
 [s_1'(\widetilde f_A\,(\nabla_{\dot b}\widetilde f)_B)]_{\rm two\ sites}
   &=\mathrm{lift}_B .
\end{aligned}
$$
Here $s_1'=s_1+s_0\delta_1-\delta_1s_0$. As in [Stage 72](../stage72/README.md), multiply the manuscript pair by $-1/4$ before reading these data in units $1/(16\pi^2)$. The lift starts at $g^2$. In every factor $\nabla_{\dot a}=\partial_{+\dot a}+g[V_{+\dot a},\,\cdot\,]$. The displayed equations concern the order $\hbar$ coefficient of the physical field projection. They do not determine higher powers of the supersymmetry ghost. For a gauge-invariant input the physical charge also needs [the gauge projection](../stage43/DESCENT.md).

## 2. Absolute degree and momentum integration

In a one-loop graph without bridges every vertex has two internal half-edges. A bulk vertex of valence $k$ costs $g^{k-2}$ and leaves $k-2$ outputs. The insertion with two letters obeys the same count after expanding both nonlinear letters. The evanescent action insertion $\Delta_0$ is cubic of order $g$. Thus the power $j$ of $g$ equals the number of output fields. For $m$ ordinary plus derivatives, the dimension of the output of the charge is $9/2+m$. With $l$ gauginos and $j-l$ vectors the momentum degree is
$$
  \frac92+m-\frac32l-(j-l)=\frac{9-l}{2}+m-j.
$$
The pure auxiliary field has no interaction vertex in these graphs. With odd fermion number and $m=1$, only $l=1,j\le5$ or $l=3,j\le4$ enter. With $V_{\dot b}\widetilde f$ instead the output dimension is $7/2$, so only $l=1,j\le3$ enter. Degree zero means the constant Taylor coefficient of the local pole. The unexpanded massless integral is never evaluated at zero external momenta.

[The vertex reader](../stage52/vertices.py) first checks the primitive entries against integer multiples of powers of two. [The contraction](integrand.py) retains external spinor and vector components and both orientations of every Majorana edge. The two insertions are $\mathfrak E_\sharp(\mathfrak f)\mathfrak f+\mathfrak f\mathfrak E_\sharp(\mathfrak f)$ and $\Delta_0\otimes\mathfrak f\mathfrak f$. A derivative on a nonlinear letter multiplies by $i$ times the **sum** of its slot momenta.

With $N$ denominator lines, $r$ hatted momenta and loop monomial $k_{+\dot0}^u k_{+\dot1}^v k_{-\dot0}^{a} k_{-\dot1}^{b}$, the [radial pole condition](../stage52/POLE.md) requires
$$
 a+b+r/2\ \ge\ N-2.
$$
The retained monomials of the one-gaugino channel saturate the inequality and carry no external minus component. This check precedes summing different graphs. Hatted dimension $d-4=-2\epsilon$ makes only orders zero and one relevant to a simple pole. For the product $P(k_0,k_1)$ of the plus powers and all derivative factors, with $k_i=k_{+\dot i}$, the barred Wick pairs give
$$
 (-1)^b\,\partial_{k_0}^{b}\partial_{k_1}^{a}P(-K_0,-K_1).
$$
Here the shift $K$ is the barycentric combination of the $N$ momentum shifts $P_i$ in the denominators $(k+P_i)^2$. For a monomial left after the differentiations the simplex integral with measure $\delta(1-\sum_{\substack{i=1\\\mathrm{lines}}}^N x_i)\prod_{i=1}^N dx_i$ on $x_i\ge0$ is
$$
 \int (-K_0)^u(-K_1)^v
 =\frac{(-1)^{u+v}u!v!}{(N+u+v-1)!}
 [t^u z^v]\prod_{i=1}^N(1-tP_{i,0}-zP_{i,1})^{-1}.
$$
The brackets extract a Taylor coefficient. Expanding both powers of $K$ and integrating $\prod_i x_i^{m_i}$ produces $\prod_i m_i!/(N-1+\sum_{\substack{i=1\\\mathrm{lines}}}^N m_i)!$, giving the stated formula. The hatted pairs supply $2^{-r/2}$ in these conventions. The two orientations carry $1/2$ each.

[The remaining fermion channels](sectors.py) give zero already before the simplex integral. At orders $1,3,4$ the external lists with one gaugino and no vector, three gauginos, and three gauginos and one vector have $8,1152,26304$ labelled contractions respectively. Of the $16,4032,82560$ branches, none both pass the radial condition and have hatted trace order zero or one. The last list uses the constant Taylor coefficient. Plus derivatives supply no minus index. At zero gauge ghost the Ward degree in §1 has gauge ghost number zero, excluding a free ghost. The raw tests also check that the candidate one-ghost lists do not occur.

## 3. The cubic finite pairs

Keep the ordered colour chains $T$ from [Stage 72 §2](../stage72/README.md#2-an-exact-obstruction-test). For both cubic pair terms, assign
$$
  x=V_{\dot b},\qquad y=V_{\dot a},\qquad z=\bar\lambda^{\dot a}
$$
in the table. A permutation specifies the order of arguments of $T$, keeping the fields tied to their slots. The pair $Z$ acts on $(c,\partial_{\dot b}\widetilde f)$. The pair in the second row acts on $(\bar\lambda_{\dot b},\widetilde f)$. The entries are coefficients of the homogeneous three-field part. The [two-field terms](../stage72/CONNECTION.md#2-fix-the-finite-pair) use only the **linear** $f$ and $E$.

| Pair at $g^3$ | $xyz$ | $xzy$ | $yxz$ | $yzx$ | $zxy$ | $zyx$ |
|---|---:|---:|---:|---:|---:|---:|
| $Z$ | $0$ | $11/24$ | $-1/12$ | $-7/12$ | $0$ | $0$ |
| $(\bar\lambda_{\dot b},\widetilde f)$ | $1/8$ | $3/8$ | $0$ | $-1/2$ | $-1/4$ | $1/4$ |

**First row.** Use $D$ for the two-site graph output. At field degrees two and three subtract the ordinary derivative prediction in §1, [the rotations of $P/4$ and $Z$](../stage38/deriv_g3/ghost/ghost38.py#L181-L200), and the two covariant variations with coefficients from [Stage 72 §3](../stage72/README.md#3-reconstruct-the-full-residual). Divide by $E_{\rm lin}=i(p_{0,+\dot0}\bar\lambda_{\dot1}-p_{0,+\dot1}\bar\lambda_{\dot0})$ at each degree. Before taking the next quotient insert the nonlinear part of the **same** $E$.

Explicitly, for each coefficient $R$ of an associative colour word, take $a$ to be its coefficient of $\bar\lambda_{\dot1}$. The quotient and the remainder are
$$
 q=\frac{a-a|_{p_{0,+\dot0}=0}}{i p_{0,+\dot0}},\qquad R-q E_{\rm lin}.
$$
For a new vector of colour $D$ and momentum $p_j$ use
$$
 C\longmapsto DC-CD,\qquad p_0\longmapsto p_0+p_j,\qquad
 q\longmapsto q\big|_{p_0\to p_0+p_j}\, V_{j,\dot a}\bar\lambda^{\dot a}.
$$
$C$ labels the slot previously occupied by $E_{\rm lin}$. Sum over the choice of new vector among the labelled outputs. This is the Leibniz expansion of derivatives on $[V_{\dot a},\bar\lambda^{\dot a}]$.

At $g^4$ each of 24 words ending in $B$ has a residual. [cubic.py](cubic.py) equates its coefficients to those of the two signed rotations of an arbitrary six-component $Z$ above. Each of the four systems (word $A$ or $B$, $\dot b=\dot0$ or $\dot1$) has the same singleton solution. After the subtraction, all remainders vanish. The 24 quotients contain no momenta. At $g^5$ use the nonlinear curvature in the two rotations of the **unchanged** $Z$ and complete all 24 quotients by the formula above. Every one of the 120 word remainders vanishes. Omitting either contribution gives a nonzero result in each system.

**Second row.** Compute $V_{\dot b}\mathfrak f$ once more, now at order three. In curvature-pair units the six coefficients of its raw variation multiplied by $i/2$ are
$$
 \left(-\tfrac14,-\tfrac1{24},-\tfrac1{12},\tfrac5{12},\tfrac12,-\tfrac12\right).
$$
The $g[c,V_{\dot b}]$ term in $s_0 V_{\dot b}$ subtracts $1/4$ in position $xzy$. At order three the derivative of the fixed $P$ has no three-field part. The $(\partial c,\widetilde f)$ pair therefore subtracts the first row of the table. What remains is
$$
 \left(-\tfrac14,-\tfrac34,0,1,\tfrac12,-\tfrac12\right).
$$
Adding twice the second row gives zero. The active connection–curvature pair consequently vanishes at all allowed powers in this projection.

## 4. The product check

In the term with a spectator $V_{\dot b}$, use the **raw zero-jet graph sum** less the two $P/4$ rotations. If $wB$ is its word in the free associative expansion rooted at $A$, adding the connection on the first index gives $V_{\dot b}wB$ among words ending in $B$. Adding it on the second gives $-wV_{\dot b}B$. Indeed the two insertions before retaining the final $B$ are $[V_{\dot b},wB]$ and $w[B,V_{\dot b}]$.

These coefficients suffice. In the multilinear free Lie algebra a bracket with $B$ in the chosen branch can be rewritten by $[[x,y],z]=[x,[y,z]]-[y,[x,z]]$ until it is right nested with last entry $B$. The associative expansion has precisely one word ending in $B$ per such bracket. Its coefficient is one. Thus the comparison is universal for invariant metric Lie algebras even when a particular algebra has more identities.

[product_rule.py](product_rule.py) subtracts the rotation of the independently determined zero-jet equation terms. It recovers exactly the positive rotation of $\mathrm{lift}_0$ at $g^3,g^4,g^5$, cancelling the negative one in §1. The $V$–curvature terms vanish by §3. The product rule for the finite redefinition follows from its letter and pair prescription and from the fact that $s_0$ is a derivation. Equivalently the commutator of a derivation with a differential operator of order at most two is still of order at most two.

## 5. Reproduction

```sh
python3 -B research.py check 72 73
python3 -B stage73/check.py --graphs | diff -u stage73/graphs.log -
```

The first command checks the saved [ten polynomial tables](out) and the lower-order data. The second regenerates the graphs. [graphs.log](graphs.log) compares 14 connection entries, 60 quadratic-order entries, 118 zero-jet and 576 differentiated cubic-order entries, and 672 quartic-order entries. The [fast log](check.log) includes the omission tests. For the top two powers, fixing one labelling of the identical vector slots and then summing every permutation of momenta, colours and polarizations gives the original labelled contractions. The gaugino is kept in slot 0 throughout.

| Insertion | Order | Labelled contractions | Vector labellings evaluated before permutation | Words ending in $B$ per differentiated input |
|---|---:|---:|---:|---:|
| $V_{\dot b}\mathfrak f$ | 3 | 816 | 408 | 6 |
| First curvature derivative | 4 | 60,192 | 10,032 | 24 |
| First curvature derivative | 5 | 1,978,368 | 82,432 | 120 |

The integer contraction and the older component engine share the local vertices and the hatted Clifford convention. These are internal comparisons. The exact polynomial identities require no rank estimate or floating-point fit.
