# Radial adjoints from local Ward identities

[Action](ACTION.md) · [Brackets](ALGEBRA.md) · [Definitions §§4–5](../n4/definitions.md#4-conjugations) · [Derivative matrices](MATRICES.md)

**Domain.** Flat vacuum, physical local classes of gauge ghost number zero and disjoint supports. Work through relative order $g^2$ in two-point functions after factoring out tree norms as in [Chapter 8](../n4/reference/ch08_definitions.tex#L500-L536). At fixed length this is the one-loop Gram problem. The order-$\hbar$ action and source construction before the pairing allow every classical multiplicity. No positivity at finite coupling is assumed.

## 1. Two counts

After removing the common kinetic coefficient a bulk vertex of valence $k$ has coupling degree $k-2$, including classical rigid vertices. For a connected bulk graph with $m$ external lines and loop number $l$ the degree is $m+2l-2$. Discard the vacuum. A single adjoint leg vanishes and $m\ge2,\ l\ge2$ starts at degree four. The action just constructed suffices through relative degree two.

For one source of length $k$ the count is $m+2l-k$. Apply this **before** truncating the linear-source map. A three-to-one insertion can have $l=2$ and degree two. Include it in the general identity. The fixed-length matrices in this stage have $m=k$. Changes by one letter require also the terms of degree one from each side.

At finite transfer endpoint $T$ differentiate the source identity. In [N=4 notation](../n4/definitions.md#2-quantisation-and-quantum-differential),
$$
 d_T M[T]=(LM)[T],\qquad L=d_{CE}+\Lambda,\qquad L^2=0 .
$$
The arity-one maps descend to cohomology of the arity-zero gauge differential $\Lambda^{(0)}$. The arity-two equation gives
$$
 [\Lambda^{(1)}(X),\Lambda^{(1)}(Y)]_{\rm gr}
   =-\Lambda^{(1)}([X,Y])+[\Lambda^{(0)},\text{arity-two homotopy}]_{\rm gr}.
$$
The subscript denotes the commutator with the parity sign. The source coefficient with both rigid arguments includes the quadratic antifield vertex. These are local identities, with $T$ finite.

## 2. Boundary estimate

For a homogeneous generator $Y$ of dimension shift $d$ in [ALGEBRA](ALGEBRA.md), multiply its transformation vertex by a smooth test equal to one inside radius $R$ and zero outside $2R$, obtained by dilation. Work after the UV limit. Give the ordinary interactions a second cutoff equal to one on a neighbourhood of the first support and both operators, and remove it first. With compact vertices the full Gaussian identity is [SOURCES §2](../stage43/SOURCES.md#2-local-master-field-from-separated-tests). At zero field the linear free differential vanishes. Its coefficient with one localized generator and two operators contains

1. both local transformations, including the sign from moving $Y$ past the first operator,
2. terms with a gauge variation of an operator, zero for closed representatives,
3. terms on the shell with at least one derivative of the first test.

Indeed no local vertex touches both disjoint supports. Wherever the test is constant, integrate by parts and apply the action and single-source identities. Equivalently, in momentum space the remaining polynomial vanishes at zero test momentum and is in the ideal of its components. A term with $j\ge1$ test derivatives and $k$ explicit coordinates therefore has field-and-derivative dimension $4+d-j+k$ and test factor bounded by a constant times $R^{k-j}$.

On an annulus of size $r$ a free line with endpoint dimensions $h,h'$ at this separation is bounded by a constant times $r^{-h-h'}$, counting derivatives in the endpoint dimensions. On ghost-neutral cuts one can use $1,1$ in place of $0,2$ on the ghost line. Collapse algebraic contacts first. A subtracted homogeneous kernel on a rescaled compact region obeys the same degree bound with powers of $\log r$. Indeed rescaling its Taylor extension changes only a derivative of delta of exactly the missing degree, with lower subtractions treated first. The massless prescription removes power terms.

Split ordinary vertices into dyadic annuli from the fixed insertions. Group comparable radii, enlarging annuli at the interfaces. There are at most two ordinary cubic vertices or one quartic or kinetic counterterm at this order. Integrate each group after rescaling to a compact annulus as a subtracted distribution on the smooth lines to other groups. A derivative in the rescaled coordinates on a crossing line costs no loss since the distance is bounded below by a fixed fraction of the larger radius. Each ordinary integrated dimension cancels its measure if all line ends are counted at their own scale. On a crossing line from radius $r$ to $r'>r$ the true estimate gains $(r/r')^h$ with $h$ on the inner end. At each cut a single adjoint leg would give an invariant vector, hence zero. A connected term has at least two crossing legs with total inner dimension at least two. Group the colour contractions before discarding a one-line cut. Thus across each empty interval of radii one gains at least $(r/r')^2$. Ordinary vertices beyond the shell give a convergent geometric sum, also proving removal of the second cutoff.

The shell, including its measure, is consequently bounded up to a polynomial in $\log R$ by
$$
 R^{4+k-j-(4+d-j+k)}R^{-2}=R^{-d-2}.
$$
For $Y=Q,S,K$ the exponents are $-5/2,-3/2,-1$. Disconnected vacuum pieces cancel in the connected coefficient. This uses the physical variation on the shell, without taking the unvaried $K$ cochain to infinity. The same estimates with no shell give the separated limit. For gauge-exact decoupling localize the gauge variation with a degree-minus-one operator. Now the shell has ghost number one and the inner ends have opposite ghost number. The $0,2$ assignment adds one to their total dimension relative to $1,1$. Even a loss of one power in the gauge estimate would suffice.


## 3. The special conformal identity and adjoint

Let $B$ denote the separated connected two-point function. The shell calculation gives
$$
 B(\Lambda^{(1)}(Y)F,G)+(-1)^{|Y||F|}B(F,\Lambda^{(1)}(Y)G)=0.
$$
An independent argument for $K$ uses just $S,\bar S$. Write $U,V$ for their odd operations on cohomology. Moving each operation twice gives
$$
 B(UV F,G)=-B(F,VU G),\qquad B(VU F,G)=-B(F,UV G).
$$
Their anticommutator gives the corresponding special conformal transformation with the algebra sign. The two spinor components at fixed flavour span all four vector directions. This proves the $K$ Ward identity without a limit of any insertion with two rigid arguments.

Use the reflection $\Theta_n$ and reversed order of odd factors of [Chapter 8](../n4/reference/ch08_definitions.tex#L404-L445), with the square-zero gauge. Assign the nonminimal pair by the gauge fermion and its differential, equivalently eliminate it before reflecting. Reflection preserves the gauge-fixed kinetic form and the Lorenz condition. The scalar heat kernel depends on squared distance, its derivative reflects as a vector, and the spinor line intertwines by the Clifford multiplications at its ends. The singular subtractions are real. Use the reflection-compatible finite counterterms of [ALGEBRA](ALGEBRA.md). Therefore
$$
 (\Lambda^{(1)}(X)F)^{\Theta_n}
 =(-1)^{1+|F||X|}\Lambda^{(1)}(X^{\dagger_n})F^{\Theta_n}.
$$
The Ward sign cancels this sign. The reflection form has adjoint $X^{\dagger_n}$.

Use $\delta^\hbar=\Lambda^{(1)}(P_n)-\Lambda^{(1)}(K_n)$ of [the radial definition](../n4/definitions.md#4-conjugations). The Ward identity moves its exponential to the other argument with opposite parameter. The arity-two relation exponentiates on cohomology. The classical map is the sphere rotation of angle $\pi/2$ taking the reflection plane to the unit sphere. On $x=tn$ the vector field has component $1+t^2$, so its time-$\pi/4$ flow is $(t+1)/(1-t)$. Conjugating $t\mapsto-t$ gives $1/t$. In the two spinor blocks $\xi,\rho(n)\eta$ the rotation has cosine and sine $1/\sqrt2$. Conjugating the reflection gives $-\overline\eta-\rho(x)\overline\xi$. Thus
$$
 (Q^i_\alpha)^\dagger=-S^\alpha{}_i,\qquad
 (\bar Q_{\dot\alpha i})^\dagger=\bar S^{\dot\alpha i},
 \qquad P_b^\dagger=-K_{\bar b},\qquad\Delta^\dagger=\Delta .
$$
No inversion symmetry of the regulator has been assumed. At the origin use the reflection pairing of the rotated operators. The limiting centres are $-n,n$ with smooth conformal factors, so the limit follows from the separated estimate. On finite jets one first transports the centre and then solves a finite matrix equation on jets of bounded engineering dimension. The intrinsic $K$ part lowers dimension.

For an adjoint pair $X,Y$ in coefficient columns and radial matrix $G$, one has $\bar X^{\mathsf T}G=GY$. At fixed length put $R=\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1$ and let $X^{\rm adj}$ use the tree metric. Equating coefficients gives
$$
 S_1=-Q_1^{\rm adj}+S_0R-RS_0,\qquad
 \bar S_1=\bar Q_1^{\rm adj}+\bar S_0 R-R\bar S_0,\qquad
 K_1=-P_1^{\rm adj}+K_0R-RK_0 .
$$
Conjugate the vector argument in the last formula. At common classical weight $D_1=D_1^{\rm adj}$. With length changes write the next orders as $1/2,1$ in the terminology of Chapter 8. With $R_{1/2}$ the relative matrix at degree one in $g$, the equations are
$$
 Y_{1/2}=X_{1/2}^{\rm adj}+[Y_0,R_{1/2}],\qquad
 Y_1=X_1^{\rm adj}+[Y_0,R]+X_{1/2}^{\rm adj}R_{1/2}-R_{1/2}Y_{1/2}.
$$
These are identities on physical classes. They impose no adjoint on a nonclosed BV representative.
