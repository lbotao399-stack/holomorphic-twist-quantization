# Proper subtractions and Gaussian integral

[Polynomial (4)](TREES.md#3-a-marked-prefix-of-the-path) · [Subgraph tests](forests.py) · [Jacobian tests](network.py)

## 1. Take the pole on open indices

Use [the ordinary cut forest](../papers/I_dr_axiomatic/sections/s11_allloops.tex#L93-L157), as in [Stage 26](../stage26/twoloop/README.md#1-what-is-computed). The tree stratum is already removed in taking $E_{\mathfrak f}$. Close a hat trace only if it is internal. In a proper primitive logarithmic integral the pole projector retains the residue divided by $\epsilon$ on open tensors. For a cut subgraph the lower Ward insertion also retains the finite value from an internal trace times this pole,
$$
 \frac{\hat g^m{}_m}{\epsilon}=-2 .
$$
The two operations together retain the entire residue polynomial with that trace evaluated in $d$ dimensions.

Here this statement can be applied **before summing the places of the mark**. At each off-path merger an individual marked spinor carries $i\hat{\not p}$ on the left of the spinor current of the whole branch, with $p$ the momentum of the marked leaf. Ordinary transport uses the first spinor row. In (2) of [the tree calculation](TREES.md) the marked $\hat q$ is then replaced by $\hat p$ in one slot only. Thus every term at the tested ends contains exactly one pair of hat momenta, one on the marked leaf, and no minus momentum. There is no independent closed metric or Clifford cycle. This follows also for the ghost vertex, which selects the $\lambda_-$ component. There is no internal hat trace from averaging this pair in a component avoiding the mark. The marked leaf momentum there is fixed.

More explicitly, choose the loop variables of a subgraph to fix all momenta of its complement. A polynomial identity after contraction with that complement holds coefficient by coefficient in the inner momenta. Taking a Gaussian mean, replacing an inner pair by its covariance, and taking the logarithmic residue are linear on those coefficients. If the hat pair closes internally, the preceding finite insertion is essential for this argument. If it crosses a leg, keep the open tensor times the pole and contract only after gluing. A single inside momentum not used in a variance is replaced by its full mean, including the exterior hats. The tree formulas involve no $d$-dependent scalar before tracing and produce at most one trace after gluing. Thus the pole and lower-insertion rule has the same effect as these linear replacements on the tested numerator. In particular a cancellation of two open components cannot be spoiled by treating one of their traces as four-dimensional. The following count will reduce every nonzero candidate at the first contraction to a primitive log. The argument applies recursively from the innermost subgraph.

## 2. Proper subgraphs

All loops pass through the root. Split a subgraph there and take a connected tree piece with $k$ spokes and $p$ other ports, including ordinary external legs. A port is a half-edge of the piece left free by this subgraph. With $v$ bulk vertices, $I$ internal lines including the spokes and $l$ loops after identification,
$$
 3v=2(v-1)+k+p,\qquad v=k+p-2,\quad
 I=v-1+k,\quad l=k-1,\quad I-2l=p-1 .
$$
One port is necessary since the whole graph has external legs. Multiple pieces have independent loop variables at fixed ports. Holomorphic derivatives pair neither with each other nor with hats. There is at most one Gaussian pair, and it lowers the exponent $I-2l$ by one. A divergent term therefore needs $p=1$ or $p=2$.

With one port the piece is a complete attached branch. For $l>0$ some pair of spokes ends at the same vertex. Their plus means are parallel since they have the same voltage drop. Their merger carries the determinant of these means even at a specified mark. It is zero for every external momentum of the piece. This kills both the leading and mass-dependent subtractions before extracting their Laurent terms. It also treats a branched tree in a nested forest. Until one of the two parallel lines is contracted the two means remain parallel. If a subgraph touches their common vertex, bridgelessness requires at least one of the two spokes in it. If only one is contracted the other becomes a self-line of the new root with zero mean. If both are contracted their inner mean determinant already vanishes. There are no plus variances to differentiate this determinant. Equivalently these are consecutive limits of the same parallel-current identity as successive ratios of resistance scales tend to zero.

For $p=2$ an inner variance is necessary. Only the piece carrying the mark can use it. In an unbranched path such a piece consists of an interval $[a,z]$, $a<z$, and all its spokes. Missing an interior spoke would give a third port. The independent inner hats are those of $r_{a+1},\dots,r_z$. In (4) a variance inside this interval omits only minors with indices from $a$ through $z$. For a proper interval there remains a $d_0$ on the left if $a>0$, or a $d_n$ on the right if $z<n$. On contracting the interval to the operator, each remaining nonempty path has a single external direction. Its stationary plus currents are parallel, killing the corresponding minor.

The same conclusion holds separately for a specified mark. If $a>0$, the ordinary left prefix already contains $d_0$. If $a=0$ and $z<n$, the inner variance leaves no hats to propagate. The exit vector is transverse to the fixed $r_{z+1}$ by (1) and (2), so its minus pair is a multiple of $r_{z+1,+}$. The next ordinary vertex gives zero when its spoke is parallel to this pair, also for the terminal curvature dual. At a zero exit momentum use the polynomial identity at generic nonzero collinear values. A final ghost-dual mark lies at $n$ and hence has $a>0$ in any such proper interval.

After the first variance no further variance is possible. In any larger subtraction the new pieces must have one port each to diverge. These are the initial segments from the collapsed root on the remaining paths. Their single external direction kills the first ordinary determinant by the same argument. This proves the zero for a nested forest before a further pole is taken. In particular no product of poles times a discarded higher trace is being suppressed. Pieces meeting only at the operator obey the product decomposition in [§1 of the tree calculation](TREES.md#1-open-the-root). Only the full path with all its spokes remains.

## 3. Change of variables on the full path

For spoke resistances $t_0,\ldots,t_n$ and rail resistances $u_1,\ldots,u_n$, let $B$ be the rail incidence matrix, column $i$ having $-1$ at $i-1$ and $1$ at $i$. Write $K$ for the cycle quadratic form and $U$ for its determinant,
$$
 K=\operatorname{diag}(u)+B^{\mathsf T}\operatorname{diag}(t)B,\qquad U=\det K.
$$
In the determinant frame the stationary plus currents $q_i=\alpha_i b+\beta_i c$ solve
$$
 t_{i-1} q_{i-1}-t_i q_i=u_i r_i,\qquad
 r_i=b-\sum_{\substack{0\le j<i\\\mathrm{spokes}}}q_j,\qquad
 \sum_{\substack{0\le j\le n\\\mathrm{spokes}}} q_j=b+c.
$$
In this section $q_i,r_i$ in determinants denote their plus means. Ground the operator. The two unit injections separately give strictly positive potentials and unit sums of the currents to ground. This follows by evaluating the conductance equation at a nonpositive minimum and propagating equality to the injection site. Taking a determinant with $r_i$ shows $t_i d_i=t_{i-1}d_{i-1}=\tau=t_0\beta_0$. Taking one with $q_{i-1}$ gives
$$
 t_i=\frac{\tau}{d_i},\qquad
 u_i=\tau\,\frac{\det(q_{i-1},q_i)}{d_{i-1}d_i}.
$$
These formulas give positive resistances precisely on $R_n$ at $\tau>0$ and solve the stationary equations. Uniqueness follows from $K>0$.

For the grounded conductance matrix $L=\operatorname{diag}(1/t)+B\operatorname{diag}(1/u)B^{\mathsf T}$ the corner cofactor is $\prod_i u_i^{-1}$. The inverse corner entry is the voltage $\tau$ of one endpoint under unit injection at the other. The determinant lemma gives
$$
 U=\Big(\prod_i t_i\Big)\Big(\prod_j u_j\Big)\det L
 =\frac{\prod_i t_i}{\tau}=\frac{\tau^n}{\prod_i d_i}.
$$
Differentiate the two stationary systems at fixed $t_0$. Derivatives in the independent rail currents give $K$ up to signs, once for each plus component. The first $n$ fractions in each simplex differ from the respective rail components by a triangular affine substitution with unit absolute determinant. The derivative in the ordered pairs $(t_i,u_i)$, $1\le i\le n$, is block lower triangular with diagonal columns $-q_i,-r_i$, of absolute determinant $d_i$. Finally $\partial t_0/\partial\tau=1/\beta_0=1/d_0$ at fixed fractions. Thus
$$
 \left|\det\frac{\partial(t,u)}{\partial(\tau,\alpha,\beta)}\right|
 =\frac{U^2}{\prod_i d_i}=\frac{U^3}{\tau^n}.
$$

## 4. Dimensional trace and finite coefficient

Use
$$
 \det(r_{i+1},r_{i-1})=d_{i-1}+d_i+\det(q_{i-1},q_i).
$$
The bracket in (4) therefore equals
$$
 -\frac1\tau\left(
 \sum_{\substack{1\le i\le n\\\mathrm{rails}}}u_i\hat r_i^2+
 \sum_{\substack{0\le i\le n\\\mathrm{spokes}}}t_i(\hat r_i-\hat r_{i+1})^2
 \right)=-\frac1\tau\hat r^{\mathsf T}K\hat r .
$$
The endpoint hats vanish. The covariance on the rail hats is $K^{-1}\otimes\hat g/2$. The expectation of this bracket and the remaining scalar measure at $\epsilon=0$ are
$$
 -\frac{\hat g^m{}_m}{2\tau}\operatorname{tr}(K K^{-1})
 =\frac{n\epsilon}{\tau},\qquad
 \frac{U^3}{\tau^n}U^{-2}\prod_i d_i=1 .
$$
Arbitrary plus jets pass to their stationary values. Insert a common positive infrared mass $m$ in the denominators **after** the Clifford and mixed-line reductions. The external plus plane is null. Write $\Delta=m^2(\sum_{\rm spokes} t_i+\sum_{\rm rails}u_i)|_{\tau=1}$. The scalar integral at fixed fractions is
$$
 \frac{U(1)^\epsilon}{(4\pi)^{nd/2}}
 \int_0^\infty n\epsilon\,\tau^{n\epsilon-1}e^{-\tau\Delta}\,d\tau
 =\frac{U(1)^\epsilon\Gamma(1+n\epsilon)}{(4\pi)^{nd/2}\Delta^{n\epsilon}} .
$$
The mass derivative lowers the overall degree by two. All proper subtraction terms vanish as in §2, leaving the explicit factor $\epsilon$. Thus the infrared rearrangement preserves the finite local term. At unit scale $1\ge d_i\ge\alpha_i\beta_i$ by the current sums. Both $U(1)$ and $\Delta$ are bounded below by positive constants and above by constants times inverse monomials in the fractions. At any fixed $n$ a small complex disk about zero gives an integrable product majorant with all fraction exponents greater than $-1$. The limit is $(16\pi^2)^{-n}$. Restoring a general plus frame supplies $\epsilon(b,c)^n$, since each minor in (4) has one determinant weight. Polynomiality of the local coefficient extends this identity to dependent momenta.

## 5. Colour, normalization and reversal

Strip $g^{n+1}$. In Stage 25 the ordered chain has phase $(-i)^n$ and colour tensors $F_{C I_0 U_1}\cdots F_{U_n I_n D}$, adjoining indices paired by the inverse trace metric. Each vertex gives a minus sign on writing the raised slot as $C^U{}_{I C}$. The [frame change](../stage44/FRAME.md) for $(n+1)$ curvatures and a ghost and curvature at the output multiplies by $-(-2i)^n$. Therefore
$$
 -(-2i)^n(-i)^n(-1)^{n+1}=2^n .
$$
For the fundamental trace, expand the chain in commutators as in [Paper I](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L895-L919). Each internal pair must be adjacent for an empty face, so only the forward choice and the fully reversed choice produce $n$ empty faces. Removing a pair leaves the same condition for the shorter chain. In Stage 25 these have signs $(-1)^{n+1}$ and $+1$. In Paper I each empty face gives $-N/2$ after switching to the raised structure constants. Reversing the order changes the commutator signs by $(-1)^{n+1}$ and the determinant by $(-1)^n$. Interchange $\alpha_i,\beta_{n-i}$ to recover the same ordered moment and the opposite output sign. This yields [the two ordered terms](README.md).
