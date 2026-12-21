# Stage 77. Scalar cohomology and nonabelian monopole dressings in ABJ(M)

[Matrix proof of CMZ (4.50)](CONIFOLD.md) · [Compact sectors](FLUX.md) · [Construct a representative](pencil.py) · [Exact tests](check.log)

## 1. The physical differential on the two lowest degrees

Use the matched $\bar Q_+$ of [Stage 47](../stage47/README.md), in perturbation theory at zero flux. The group is $U(N)_k\times U(N)_{-k}$. Keep the [BMHV continuation and source transformations](../stage47/BMHV.md) in $3-2\epsilon$ dimensions. Remove the Chern–Simons pairs by [the matter projection](../stage47/MATCHING.md#3-eliminating-the-remaining-chernsimons-pairs). In terms of the R charge $R$ and twisted spin $J$ the quantity $2J-R$ is
$$
 \begin{array}{c|ccc}
  &\boldsymbol\phi &\boldsymbol\psi&\partial_z\\ \hline
 2J-R &0&1&2
 \end{array}
 \qquad \Delta_{\bar Q_+}(2J-R)=-1 .
$$
Thus cochains of degree zero are scalar polynomials, and an incoming term must have one dual letter and no derivatives. The four scalars are the two matrices $A_i$ and two matrices $B_j$. The dual is the oppositely directed odd matrix with physical leading term $-i\bar\psi_-$. Gauge invariance means simultaneous invariance at both nodes.

For derivative-free matter inputs the [positive-loop rule](../stage47/ABJM.md#1-derivative-free-matter-inputs) requires three dual letters. Hence the first positive-loop operation in each perturbation series for the projection already vanishes on these two degrees. There is no correction through an intermediate connection pair. The exact differential on invariant polynomials in these degrees is
$$
 Q_\hbar P(\boldsymbol\phi)=0,\qquad
 Q_\hbar\big(\boldsymbol\psi_i P^i(\boldsymbol\phi)\big)
 =-(\partial_i W)P^i(\boldsymbol\phi)
$$
with the scalar slot $i$ including both matrix indices. The potential is
$$
 W=\frac{4\pi}{k}\operatorname{Tr}(A_1 B_1 A_2 B_2-A_1 B_2 A_2 B_1).
$$
Averaging the preimage of any invariant F-term polynomial over both unitary groups gives an invariant preimage. Consequently the degree-zero cohomology is exactly the neutral invariant part of the F-term quotient, coefficientwise in $\hbar$. No reducedness assumption on the equations is needed.

By [the determinant theorem](CONIFOLD.md), restriction to diagonal matrices is an isomorphism here to the permutation-invariant polynomials of $N$ one-colour tuples, **each** with the same number of forward and backward arrows. An inverse on the orbit basis is [the coefficient of the neutral determinant](CONIFOLD.md#5-exhaustion-of-the-matrix-polynomials). Lift the resulting normal product to a physical operator by [the single-source map](../stage47/MATCHING.md#2-the-operator-chain-map). The polynomial multiplication statement is about representatives in the quotient. Contact terms in a prescribed physical scheme still require the higher source derivatives.

For a prescribed scalar monopole with matching left and right flux lists use the nonzero determinant weights $B=km$ on each nonzero flux block, with $m$ its magnetic charge. [FLUX §§1–2](FLUX.md) computes the complete scalar character under the compact monopole prescription, also for unequal admissible ranks. [FLUX §3](FLUX.md#3-an-unsigned-sector-from-the-compact-index) gives a compact cohomology count from the superconformal index on a specified extremal subspace at equal ranks. The compact results concern scalar states. They do not compute the differential on general excited monopole harmonics.

## 2. An exact change of representative

For two left and two right colours, compare the two block determinants
$$
 \begin{aligned}
 M&=\begin{pmatrix}A_1 B_1 A_1&A_2\\ A_1&A_2 B_2 A_2\end{pmatrix},
 & C&=\begin{pmatrix}-A_2&A_1 B_1 A_1 B_2 A_2\\-A_2&A_1\end{pmatrix}.
 \end{aligned}
$$
On one colour their scalar determinants are identical. On the unconstrained matrices factor $A_1,A_2$ off the two block columns of $M$, and subtract the second row of blocks from the first in $C$. For arbitrary equal rank this gives
$$
 \begin{aligned}
 \det M&=\det A_1\det A_2\det(A_1 B_1 A_2 B_2-1),\\
 \det C&=\det A_1\det A_2\det(A_1 B_2 A_2 B_1-1).
 \end{aligned}
$$
The last step uses $\det(1-XY)=\det(1-YX)$. At rank two the highest determinant terms cancel by multiplicativity. Since $\det(X-1)=1-\operatorname{Tr}X+\det X$,
$$
 \begin{aligned}
 \det M-\det C
 &=-\frac{k}{4\pi}\det A_1\det A_2\,W\\
 &=Q_\hbar\left(\frac{k}{4\pi}\det A_1\det A_2
         \operatorname{Tr}(A_1\boldsymbol\psi_{A_1})\right).
 \end{aligned}
$$
Here the displayed variation is covariant, with the constant gauge rotation removed. Both sides have determinant weight two. For an actual **zero-flux invariant** multiply both sides by $(\det B_1)^2$. The resulting equation uses the physical matched charge of §1. The coefficient of the odd letter includes its physical factor $-i$ when using the conjugate fermion.

For general rank set $X(z)=A_1 B_2 A_2 B_1-1+z A_1(B_1 A_2 B_2-B_2 A_2 B_1)$ for $0\le z\le1$. The corresponding primitive in the covariant equation is
$$
 -\frac{k}{4\pi}\det A_1\det A_2
 \int_0^1 \operatorname{Tr}\big(\operatorname{adj}(X(z))A_1\boldsymbol\psi_{A_1}\big)\,dz.
$$
Vary the dual. The integrand becomes the derivative of the determinant after including the prefactor $-k/(4\pi)$. This uses cofactors and also holds at singular matrices.

## 3. Reproduce

~~~sh
python3 -B stage77/pencil.py 2,0,0,0 0,2,0,0
python3 -B stage77/pencil.py 1,0,1,0 0,1,0,1
python3 -B stage77/check.py | diff -u stage77/check.log -
~~~

Each argument of [pencil.py](pencil.py) gives the four nonnegative exponents $A_1,A_2,B_1,B_2$ of one colour. Use equal determinant weight within a block. Rows precede columns in the output labels. The first command is a weight-two polynomial from [FLUX §2](FLUX.md#2-four-scalar-letters). The second has zero weight. [operators.py](operators.py) checks the orbit multiplicities, the 96-term difference, its signed preimage and the integral.

[quotient.py](quotient.py) computes independently in the full matrix ring. At fixed four field counts and diagonal weights, form every monomial and every multiple of an entry of a cubic F-term. Subtract the exact rational rank of this relation matrix from the monomial count. To extract determinant multiplicity multiply this quotient character by the two Weyl denominators and take weight $(B,\ldots,B;-B,\ldots,-B)$. The denominators here are the products of $1-e^{-\alpha}$ over positive roots $\alpha$. Indeed in the Weyl character formula the desired weight plus the Weyl vector is strictly dominant. Only that highest weight and the identity Weyl permutation can contribute. The program combines Weyl-equivalent weights and uses integer row operations. It checks every flavour orbit through total degrees $10,6,5$ for ranks $2,3,4$ respectively.

[flux.py](flux.py) compares separate magnetic blocks via the cycle formula with direct enumeration of multiset occupations. It checks all four powers through degree ten at levels $1,2,3,-4,5$ and ranks one to five. The rank-two coefficients at levels one and two include [CMZ (4.32), (4.35)](https://arxiv.org/pdf/1607.05728#page=41). The extremal tests compute the bare exponents and the two holonomy projections separately.
