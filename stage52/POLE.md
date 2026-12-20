# The one-loop pole with arbitrarily many plus derivatives

[Stage 25 spinors](../stage25/conventions.py) · [Sterile action](../stage26/chiral/smodel.py) · [First-principles sum](loop.py) · [Pole](pole.py) · [Cartesian test](angular.py)

## 1. Restriction after the physical Wick expansion

Use $d=4-2\epsilon$, $e^{S/\hbar}$ and the Feynman-gauge action of [Stage 25](../stage25/model.py). Use the chiral representation and anti-representation in [Stage 26](../stage26/chiral/README.md). For the Majorana matter field $\Psi$ and its sterile partner $Z$ the propagators have numerators
$$
 \begin{aligned}
 \langle\Psi\Psi^T\rangle\,p^2=\langle ZZ^T\rangle\,p^2
   &=-i\bar\gamma^\mu p_\mu C_d^{-1},\\
 \langle\Psi Z^T\rangle\,p^2=\langle Z\Psi^T\rangle\,p^2
   &=-i\widehat\gamma^m p_m C_d^{-1}.
 \end{aligned}
$$
Here $C_d$ is the continued charge-conjugation matrix. The gaugino has the sum of both numerators. The earlier field in the ordered product has momentum $p$. The ghost propagator has sign $+$ for $c,\bar c$ and $-$ for $\bar c,c$. The constant $D,D$ and $F,\bar F$ lines give $-1$ and carry no denominator. The four-dimensional matter gauge vertex has only the physical barred block. Thus $s_{\rm BRST}$ applied to the hatted sterile kinetic mixing is required even with all external fields physical.

Each ring is rooted at the composite insertion. Pick an ordered pair of internal slots at every vertex. Contract the remaining two slots with the labelled outputs. The sign is the parity of the permutation of the odd slots into the ordered line pairs followed by the external slots. For a breaking insertion moved across the source include $(-1)^{|\mathcal O|}$. Interchanging the two directions of traversal gives the factor $1/2$. [tensor.py](tensor.py) takes a matrix trace with the last propagator transposed to compensate its position in this ordering.

For hatted Clifford words [the metric projection](../stage25/bmhv.py#L49-L101) pairs positions with the crossing sign and one minus sign per Clifford pair. Pair hatted loop momenta without a crossing sign. Each closed index cycle contributes $d-4$. This is the prescribed projection on physical spinors at one loop. No evanescent subgraph may be projected this way before a higher-loop subtraction.

## 2. Radial equation

Write $b,c$ for the two external momenta in the holomorphic plane. The ghost $c$ in a field slot is distinguished by its slot. The $n$ nonconstant lines have momenta $s_i k+P_i$ with $s_i=\pm1$. For simplex coordinates $x_i$ put
$$
 K=\sum_{\substack{1\le i\le n\\\text{denominator lines}}}x_i s_iP_i,\qquad
 k=\ell-K,\qquad
 \Delta=\sum_{\substack{1\le i\le n\\\text{denominator lines}}}x_iP_i^2-K^2=0.
$$
The last equality uses $b^2=b\cdot c=c^2=0$. Take the ultraviolet residue with an infrared mass first. With $2j$ powers of $\ell$ the Feynman prefactor and the angular and radial integrals give, per pairing, for infrared mass $m$,
$$
 \frac{\Gamma(n)}{(4\pi)^{d/2}}
 \frac{\Gamma(j+d/2)\Gamma(n-j-d/2)}
 {\Gamma(d/2)\Gamma(n)}
 \frac{(m^2+\Delta)^{d/2+j-n}}
 {2^j\Gamma(j+d/2)/\Gamma(d/2)}
 =
 \frac{\Gamma(n-j-d/2)(m^2+\Delta)^{d/2+j-n}}{(4\pi)^{d/2}2^j}.
$$
For $j<n-2$ there is no pole. For $j>n-2$ the residue is divisible by $m^2+\Delta$. At $m=0$ and on this plane the local residue therefore selects $j=n-2$ with coefficient $2^{2-n}/(16\pi^2)$. The infrared limit is taken on the local polynomial.

The four ordered spinor components of $\bar k$ are $k_{+\dot1}, k_{+\dot2}, k_{-\dot1}, k_{-\dot2}$. With $k_{\alpha\dot\alpha}=\sigma^\mu_{\alpha\dot\alpha}k_\mu$, the matrix of pairings is
$$
 \begin{pmatrix}0&0&0&-2\\0&0&2&0\\0&2&0&0\\-2&0&0&0\end{pmatrix}.
$$
Let $u_1,u_2,v_1,v_2$ be the powers of these four components **before** the shift. Let $r$ be the number of hatted loop momenta. The shift has no minus component. Every minus component must pair with one plus component, including plus components supplied by the operator exponential. Hence
$$
 \boxed{2(v_1+v_2)+r=2n-4.}
$$

## 3. No truncation of the operator exponential

The two derivative generating variables are $\alpha,\beta$ for $X,Y$. At a source slot $i$ use $\theta_i=\alpha$ or $\beta$ according to its letter and $w_i=1$ except for the connection at parameter $s$ in the first Duhamel integral, where $w_i=s$. With $s_i$ now the loop coefficient of the incoming momentum at that slot, set
$$
 \zeta=\sum_{\substack{i\\\text{source slots}}}w_i s_i\theta_i .
$$
The external exponential is
$$
 \exp\left(i\sum_{\substack{i\\\text{source slots}}}w_i\theta_i^{\dot\alpha}
        (P_i-s_i K)_{+\dot\alpha}\right).
$$
Write $K_j=K_{+\dot j}$ and $\zeta_j$ for the coefficient multiplying $\ell_{+\dot j}$ in $\zeta\cdot\ell_+$. Removing this external exponential, the common pole unit and the already contracted hatted tensor, the answer to the radial equation is
$$
 \boxed{
 2^{-r/2}(-1)^{v_2}\,
 v_2!\,[z_1^{v_2}](z_1-K_1)^{u_1}e^{i\zeta_1z_1}\,
 v_1!\,[z_2^{v_1}](z_2-K_2)^{u_2}e^{i\zeta_2z_2}.}
$$
The brackets extract the indicated powers of the auxiliary series variables. The two factorials count bijections of plus to minus legs. The barred factors $2^{v_1+v_2}$ cancel all but $2^{-r/2}$ of the angular weight. Each extraction is finite,
$$
 v!\,[z^v](z-K)^u e^{i\zeta z}
 =\sum_{\substack{0\le j\le\min(u,v)\\\text{plus powers from the polynomial}}}
 \binom uj(-K)^{u-j}\frac{v!}{(v-j)!}(i\zeta)^{v-j}.
$$
The factor multiplying the constant coefficient of the hatted polynomial is $1/2$ for the pole. For the coefficient linear in $d-4$ the finite factor is $(-2)/2=-1$.

For $n=5$, $r=0$ and $(u_1,u_2,v_1,v_2)=(0,0,3,0)$ this gives $(i\zeta_2)^3$. At $\zeta_2=2$ the value is $-8i$. [angular.log](angular.log) compares the formula with the four separate Cartesian even moments through total numerator degree six, for each even $r$ from zero to $2n-4$ and $2\le n\le5$.

## 4. Coefficients before integration

[vertices.py](vertices.py) solves the spinor equations of [mmodel.py](../stage26/mmodel.py#L99-L109) by substitution. With $\sqrt2$ temporarily replaced by $t$ one obtains
$$
 \Xi_\phi=\Xi_{\bar F}=(-it,0,0,0)^T,\qquad
 \Xi_D=(1,0,0,0)^T.
$$
The checks cover all four barred matrices. $C^{-1}$ and the propagator blocks are checked against their exact matrices. A primitive term is linear in each of at most one action tensor and one transformation tensor. Each is at most linear in $t$. Thus a degree at most two polynomial is determined by $t=1,-1,2$. The equality tests find a single homogeneous degree for every nonzero term. The source pieces here contain no $t$.

The small primitive arrays use exactly representable dyadics. Their inputs at the three substitutions are Gaussian integers, halves and quarters. The primitive operations are outer products, matrix products and contractions in dimension at most four. The routine disables tolerance filtering, requires each entry to be bounded by 32 and checks integrality after at most six binary shifts. Every subsequent Wick product uses Python integers with explicit binary denominator, phase, and parity of the power of $\sqrt2$. The symbolic integral checks the absence of floating constants. No rational reconstruction enters.
