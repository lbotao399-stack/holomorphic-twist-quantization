# The two-loop calculation before and after proper subtractions

[Coefficient table](README.md) · [Frames](FRAME.md) · [Enumeration](ghost/graphs.py) · [Spin contractions](ghost/contractions.py) · [Exact integrals](ghost/moments.py)

## 1. Untwisted action and cut vertices

Throughout this calculation use [Stage 25](../stage25/model.py) with weight $\exp(S/\hbar)$, $\operatorname{tr}(t_It_J)=\delta_{IJ}$ and $F_{IJK}=\operatorname{tr}(t_I[t_J,t_K])$. Colour indices of the orthonormal basis are paired by its trace metric. The letter $\mathfrak f$ is
$$
 \lambda^{\ddagger-}+\frac i2
 \left(\partial_{+\dot+}V_{+\dot-}-\partial_{+\dot-}V_{+\dot+}
                      +g[V_{+\dot+},V_{+\dot-}]\right).
$$
The Clifford column is $\Lambda$ and the unit supersymmetry parameter is $\Xi=(-1,0,0,0)^{\mathsf T}$. The operator cut replaces one curvature by $-\Gamma^m\hat\nabla_m\lambda_+$, with the sign from earlier odd entries. The action cut inserts
$$
 -\frac{ig}2 F_{IJK}
 (C_d\gamma^M)^{\alpha\beta}\Lambda_\alpha^I
 \big(\Xi^{\mathsf T} C_d\gamma_M\Lambda^J\big)\Lambda_\beta^K
$$
to the **left** of the operator. Here the spinor indices include the hat space and the order of the three fermions is literal. The two cut labels in the logs are E and D respectively.

The additional external field A in the code is $\lambda^{\ddagger-}$. It is even and has no propagator. Besides the root term, the needed vertices from [the component action](../stage23/manuscript_cubic.py#L136-L155) are
$$
 -g[c,\lambda_-]\lambda^{\ddagger-},\qquad
 -\frac{ig}{4}\left([\gamma^\mu,\gamma^\nu]\Xi\right)_-
 [V_\mu,V_\nu]\lambda^{\ddagger-}.
$$
The invariant trace is implicit. The free dual vertex would have only one internal half-edge and hence a bridge. A mixed bar-hat commutator on $\Xi$ has the opposite chirality, two hatted directions preserve the $+$ slot, and $\Xi_-=0$. Thus $Q\lambda_-$ uses only the curvature with two minus indices. Directly $(\sigma^\mu)_{-\dot a}\Xi^{\mathsf T}C_d\gamma_\mu=0$ and $QV_{-\dot a}=0$. The closure defect paired with this dual is zero also in $d$ dimensions. This argument does not discard the other components of the closure defect in a general calculation.

The labels L, V and c are an outgoing gaugino, vector and ghost. Use $\bar\lambda_{\dot a}=i p_{+\dot a}c/2$ on each L output. The ghost number fixes the number of quadratic mixing vertices. For the ghost input there is one in LL and none in Lc. In LA there is one if the bulk dual vertex contains a ghost. The two pieces from $\bar c\partial_M(i\Xi^{\mathsf T}C_d\gamma^M\Lambda)$ combine on a single line. With momentum $q$ and the ordering c followed by $\Lambda$ the product is
$$
 \frac{i\,\Xi^{\mathsf T} C_d(\gamma^Mq_M)^2 C_d^{-1}}{(q^2)^2}
 =\frac{-i\,\Xi^{\mathsf T}}{q^2}.
$$
Both adjacent edges of the bivalent vertex belong to any bridgeless subgraph meeting either edge. Hence the identity precedes forest extraction. This resolves the 896 E and 384 D contractions for which [the old routing](../stage26/twoloop/eng2.py#L357-L398) has a multiple-line massless path.

| Word | Outgoing tests | Wick contractions before the bivalent reduction |
|---|---|---:|
| $c\mathfrak f\mathfrak f$ | Lc, LL | 2,138 and 14,352 |
| $\mathfrak f^3$ | LV | 26,544 |
| $\mathfrak f^3$ | cA, LA | 69 and 8,016 |
| $\bar\lambda_{\dot a}\mathfrak f\mathfrak f$ | LL | 9,768 per dotted component |

All permutations of the free inputs are read from the same multilinear contraction. A repeated ordinary vertex of multiplicity $k$ has weight $1/k!$. In LL divide by $2!$ before combining the two outgoing orders with their odd sign. For Lc there is no such factorial. In the mixed case either labelling contributes to the same ordered ghost pair after projection.

## 2. Open colour coefficients

For two independent external plus momenta first use $b=(1,0)$ and $c=(0,1)$. At $c$ take $V_+=(2,0)$ for unit $\mathfrak f$, and $(0,1)$ for the longitudinal control. A dotted $SL(2)$ change and a common dilation reach any independent pair. Jet tensors transform with all their free dotted indices. The subtracted local coefficient is homogeneous. It extends to dependent momenta by polynomiality. Selecting a basis this way does not fix the internal plus or minus variables.

After the selection in §3 every remaining colour graph is an open tree with three alternating vertices and two internal metric pairings. For endpoint colours $C,D$ and input colours $I,J,K$ use the chains
$$
 F_{CIU}\delta^{UU'}F_{U'JV}\delta^{VV'}F_{V'KD}
$$
in each of the six input orders. Invariance moves the root to $C$. The Jacobi identity $[X,[Y,Z]]=[[X,Y],Z]+[Y,[X,Z]]$ moves every branch onto the $C$ to $D$ path. Thus the chains span the universal colour factors.

To read the coefficient of one chain, contract the inputs against generators in the chosen word order, with a distinguished spectator matrix in the trace. A commutator expansion gives two empty faces only if both internal pairs become adjacent. For $I,J,K$ the coefficient of $T_C T_D$ is $-1$ on the displayed chain and zero on the other five. The coefficient of $T_D T_C$ is $+1$ on its reverse only. Here $T$ uses the Stage 25 metric. [The six-by-six matrix check](ghost/check_geometry.py) uses only trace completeness. Consequently a forward row $v$ in one word order means **minus** $v$ times that chain. For the Paper I open tensor multiply by four and replace the two metric pairings and the structure constants as in [FRAME](FRAME.md). This argument also evaluates the tree identity in metric Lie algebras with additional relations. It does not discard subleading colours of a closed trace.

## 3. Summing before integration

The [symbolic test](ghost/check_symbolic.py) separates the following cases.

1. A whole linear letter is external at the root. The active integral has only one external plus direction. Beyond its free jet slots the three-to-two coefficient requires four momentum slots from two determinants. A vector polarization can absorb one momentum and a gaugino input can supply one free dotted slot. These slots do not remove the four excess slots. The contractions left between parallel momenta vanish. Derivatives on the spectator multiply this zero. The same count applies to the local forests. See also [the single-output spin bound](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L186-L206).
2. Four lines without a spectator give two independent bubbles. There are no minus factors. One plus component in every surviving monomial is perpendicular in the determinant pairing to the required component, as tested by `double_bubble`. The Gaussian means in each bubble are multiples of its only leg, so this component is zero, also on every proper subtraction.
3. Extra connection fields in the input covariant jets cost one $g$ each. Insert arbitrary $V_{+\dot a}$ at the root with no colour restriction, one through three times. [The check](ghost/check_connections.py) finds zero on the level of the spin contractions after the hatted selection. Unexpanded derivative symbols only multiply these zero terms. This includes both external vector polarizations.
4. All remaining terms have five denominators. The three momenta leaving the root are $q_0,q_1,q_2$, with sum $b+c$. In the determinant frame their plus components are $(x,y),(z,w),(1-x-z,1-y-w)$. The first two are independent loop variables, related to each graph routing by a unimodular affine transformation.

Every chain of hatted Clifford matrices has its physical end test or a normalized trace. The code checks that at most one word can have length at least three. A rank-one or rank-two antisymmetric bilinear on the test spinor vanishes. A higher antisymmetric part in the single longer word can only contract through metric pairs after Gaussian averaging and also vanishes. This justifies the metric matching rule here.

For each of the six forward projections the three root denominators are $q_0^2q_1^2q_2^2$. The table lists the two remaining momenta, with either sign allowed on a squared denominator. The hatted squares denote contractions with $\hat g$.

| Extra lines | Numerator in the determinant frame |
|---|---|
| $q_0-b-c,\ q_0-b$ | $\hat q_0^2\big((1-y)z-(1-x)w\big)$ |
| $q_0-b,\ q_0+q_1-b$ | $-w(1-x-z)\hat q_0^2-y(1-x-z)\hat q_1^2-yz\hat q_2^2$ |
| $q_0+q_1-b,\ q_0+q_1$ | $\hat q_2^2(xw-yz)$ |

The first and last determinants are those of the two parallel spokes in their bubble. The middle row is the fan. The expansion in the code retains both minus components of each independent loop momentum and all hatted cycle powers. It verifies equality coefficient by coefficient after reducing the single hatted momentum pair to its metric contraction. The minus coefficients vanish identically. The rows are identical for the ghost, vector and dual tests. The reverse order for the curvature row gives the negative with outgoing momenta exchanged. The longitudinal test has no surviving group. A physical gaugino in slot $j$ multiplies **all three** numerators by $i q_{j,+\dot a}/2$ in this frame, verified with the input spinor vertex in place of the ghost. A polynomial in the three plus derivatives multiplies the same sum pointwise.

## 4. Proper forests

There are two loops. A proper 1PI divergent loop with $m$ denominators and $P$ inner Gaussian pairs has radial factor $\Gamma(m-2-P+\epsilon)$. There is at most one such pair. Extra plus derivatives cannot pair with one another. Before summing, the possible minus component can pair with one plus derivative and is included. Thus $m\le3$. In each five-line term every such cycle contains the root. The checks include the cycle omitted by mass rearrangement. They give at most one internal hatted metric cycle and none in a subgraph avoiding the insertion of the action defect in a D term.

Consequently the linear residue operation on the projected graphs retains the pole when the internal hat count is zero, and the finite lower Ward value $(-2\epsilon)/\epsilon$ when it is one. Both are the residue polynomial with the complete hatted trace retained. No quadratic internal trace power is truncated by this operation. For a fixed denominator group the proper cycles are determined by the loop directions of its lines. Hence the preceding sums commute with this residue operation. The inner shift of a hat momentum must still be kept if that momentum is paired outside.

For a parallel bubble the only hatted square left is external to it. The two inner means are collinear and the determinant vanishes even before the outer integration. For the fan the only candidates are the two triangles. Only an inner pair contributes. The coefficients of the left and right inner variances, with the common sign removed, are
$$
 (1-x-z)(w+y),\qquad y(1-x-z)+yz=y(1-x).
$$
The outer two lines on the left carry $q_2$ and $q_2-c$, whose mean has $1-x-z=0$. On the right they carry $q_0$ and $q_0-b$, whose mean has $y=0$. This kills both coefficients with arbitrary plus jets. In the unreduced sum pole and logarithmic terms do occur.

## 5. Common scale and the ordered measure

Write $\alpha=(x,z,1-x-z)$ and $\beta=(y,w,1-y-w)$ now for the **stationary** plus coefficients. Use $t_0,t_1,t_2$ for spoke Schwinger parameters, $u_1,u_2$ for rail parameters. The two stationary equations are
$$
 t_0 q_0+u_1(q_0-b)=t_1 q_1,\qquad
 t_1 q_1+u_2(q_0+q_1-b)=t_2 q_2.
$$
Put $\nu_1=(1-x)w+yz$ and $\tau=t_0 y$. Resolving both equations gives
$$
 (t_0,t_1,t_2,u_1,u_2)=\tau
 \left(\frac1y,\frac1{\nu_1},\frac1{1-x-z},
 \frac{xw-yz}{y\nu_1},\frac{z(1-y-w)-w(1-x-z)}{\nu_1(1-x-z)}\right).
$$
At positive resistances, injecting current at either endpoint of the path with the root grounded gives strictly positive spoke currents by the discrete maximum principle. Conservation gives the two unit sums. The inverse formulas identify rail positivity with the two strict ratio inequalities. Conversely the displayed parameters solve the equations uniquely at fixed $\tau$.

For the determinant of the loop quadratic form and the signed Jacobian, [direct differentiation](ghost/geometry.log) gives
$$
 U=(t_0+t_1+u_1)(t_1+t_2+u_2)-t_1^2
 =\frac{\tau^2}{y\nu_1(1-x-z)},\qquad
 \det\frac{\partial(t_0,t_1,t_2,u_1,u_2)}{\partial(\tau,x,z,y,w)}
 =\frac{U^3}{\tau^2}.
$$
A hatted numerator $-\hat q_i^2$ with vanishing external hats gives $\epsilon\,\partial_{t_i}\log U$. Differentiate before setting $\tau=1$. The essential contraction is
$$
\begin{aligned}
 &w(1-x-z)(t_1+t_2+u_2)
 +y(1-x-z)(t_0+u_1+t_2+u_2)
 +yz(t_0+t_1+u_1)\\
 &=2\tau .
\end{aligned}
$$
For the logarithmic coefficient use a common positive infrared mass $m$ in the denominators after the Clifford reduction. At unit scale put $\Delta=m^2(t_0+t_1+t_2+u_1+u_2)$. The external plus plane is null. The common radial integral and the Jacobian give
$$
 \frac{1}{(4\pi)^d}
 \int_0^\infty 2\epsilon \tau^{2\epsilon-1}
 e^{-\tau\Delta}\,d\tau\,
 U(1)^\epsilon
 =\frac{\Gamma(1+2\epsilon)}{(4\pi)^d}
 U(1)^\epsilon\Delta^{-2\epsilon}.
$$
The mass does not change the coefficient. Its variation lowers the overall UV degree by two, the proper projected residues just proved vanish, and the remaining hatted trace is $-2\epsilon$. The radial formula also shows independence of $m$ directly. For small complex $\epsilon$, $\nu_1\ge zw$ and all fractions are at most one. The inverse formulas bound $U(1),\Delta$ above by inverse monomials in positive fractions and below by positive constants. This gives an integrable simplex majorant for the Laurent limit. The density at zero is exactly $(16\pi^2)^{-2}$. Restoring the determinant and all input symbols gives [the table](README.md). The ordered moments follow by the independent exponential-integral calculation in [Stage 42 §4](../stage42/eft/PERIOD.md#4-exact-derivatives-of-every-order).

## 6. Second integration directly from the Wick graphs

[The independent Laurent calculation](ghost/moments.py) uses the scalar integrals of [series.py](../stage26/twoloop/series.py). It routes the two massive paths with loop momenta $k,l$ and the third with $k-l$, without using §5. A shifted denominator contributes the degree-$r$ term $(-2k\cdot p)^r/(k^2+m^2)^{r+1}$. Only the bidegrees completing all plus-minus pairings can survive. Inner and outer counterterms have independent normalized simplex variables. The quadratic inner residue includes the mass shift and the full $d$-dimensional variance.

For instance the LL channel of $c\mathfrak f\mathfrak f$ gives the following coefficients in units of the planar factor in [the table](README.md). The logs use the mass in units of the subtraction scale.

| Cut | Graph pole | Graph $\log m^2$ | Graph constant | Subtraction pole | Subtraction $\log m^2$ |
|---|---:|---:|---:|---:|---:|
| E | $-1/384$ | $1/192$ | $85/4608$ | $1/192$ | $-1/192$ |
| D | $1/384$ | $-1/192$ | $11/4608$ | $-1/192$ | $1/192$ |

The constants give $96/4608=1/48$. The three input orders give
$$
 \underbrace{\left(\tfrac1{48},\tfrac1{96},\tfrac1{48}\right)}_{\rm Lc}
 +\underbrace{\left(\tfrac1{48},\tfrac1{32},\tfrac1{48}\right)}_{\rm LL}
 =\left(\tfrac1{24},\tfrac1{24},\tfrac1{24}\right).
$$
The dual column gives $1/384+5/128=1/24$. The one-loop dual control gives $-i/12-5i/12=-i/2$. In [forest.log](ghost/forest.log) the three indices label powers of $\epsilon,\zeta(2),\log m^2$ respectively. The common $i$ at one loop and the Fourier factors of input derivatives have been stripped. [gaugino.log](ghost/gaugino.log) strips the common $i$ supplied by the incoming spinor. The mass rearrangement is a check of the summed calculation. The arbitrary-order jet identity follows from §§3–5.
