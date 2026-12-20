# Reconstruct the two-point matrices before testing the special supercharge

[W2 inputs](../n4/engine_w2/out.nosync/w2) · [Mixed conformal graphs](mixed_k.py) · [Graph output](mixed_k.log) · [Two scalar norms](SCALAR.md) · [Matrix code](gram.py) · [Matrix output](gram.log)

The derivative count $N$ here is the label in [the W2 tree family](../n4/inner_product/tree_level.md). Use the **aligned** null direction $n=(1,-i,0,0)$, $Z=A_8+iA_9$, and the fermion $\psi$ of [w2s5_tw2.py](../n4/engine_w2/src.nosync/w2s5_tw2.py). Write $d=D_n$ on fields and $d=\partial_n$ on a trace. The bases of $V_N,W_N$ are
$$
 B_k=\operatorname{tr}(d^k Z\,d^{N-k}Z),\quad 0\le k\le\lfloor N/2\rfloor,\qquad
 M_j=\operatorname{tr}(d^j Z\,d^{N-j}\psi),\quad 0\le j\le N.
$$
Columns label inputs. As in W2 let $u=-g^2N_{\rm colour}/(32\pi^2)$ with the gauge rank as the integer in $\mathfrak{su}(N_{\rm colour})$, and $L=\log(3/2)$. The matrices below are coefficients in $u$.

## 1. Mixed special conformal insertion

Use $b=(1,0,0,0)$, so $(b,n)=1$. The frame-$\Psi$ two-body kernel includes the position derivatives of $K_b$ and the variation $4\int(\bar c,\iota_b A)$ of the gauge fermion. To first order in the connection,
$$
 D_n^k Z=\partial_n^k Z+
 \sum_{\substack{0\le i<k\\\mathrm{connection\ jets}}}
 \binom{k}{i+1}[\partial_n^i A_n,\partial_n^{k-1-i} Z]
 +\text{terms with at least two connections}.
$$
The same expansion holds for $\psi$. This follows by differentiating the commutator in every position. At order $u$ in the two-field output the possible second-order term contracts two $A_n$'s, zero since $n^2=0$. The one-body terms from $-4(b,x)\mathcal N\circ j$ in the action counterterm are $8j M_{j-1}+16(N-j)M_j$ at level $N-1$, omitting absent slots.

[mixed_k.py](mixed_k.py) inserts the full operators into the original W2 kernel, with a fresh cubic and quartic cache. The allowed polynomials have degree $N-1$ in the two longitudinal momenta. The fully symmetrized highest-spin projection and the maximal flavour weight force one $Z$ and one $\psi$. The on-shell Weyl relation kills a contracted spinor derivative. Thus $N$ distinct momentum ratios determine the result. The additional noncollinear point checks every column. The matrices are
$$
\begin{aligned}
 K_1(W_1)&=(11/3-2L)\begin{pmatrix}1&-1\end{pmatrix},\\
 K_1(W_2)&=
 \begin{pmatrix}
 260/9-4L&-83/9+2L&-94/9\\
 -296/9-4L/3&41/9-2L/3&214/9+8L/3
 \end{pmatrix}.
\end{aligned}
$$
On each family $K_1d-dK_1=-D_1$ wherever both sides are available. At $W_0$ the intrinsic $K$ action vanishes. A spinor output of dimension $3/2$ would have to be a trace of one adjoint field. Translation then fixes $K_1(W_0(x))=-(b,x)D_1(W_0)=0$.

## 2. Radial and axial reflection coefficients

Write $K=K_0+uK_1$. Acting on a single letter with $r$ derivatives, $-K_0/2$ lowers $r$ with coefficient $r^2$ for $Z$ and $r(r+1)$ for $\psi$. The factor in the radial metric is $4^N$ because $-K_{\bar n}$ acts by twice $-K_b$ on these aligned jets. Remove $4^N$ as in the [tree matrix](../n4/inner_product/tree_gram.py). The remaining diagonal entries are
$$
 \mathrm{Gram}_{V,k}=(k!)^2((N-k)!)^2(1+\delta_{2k,N}),\qquad
 \mathrm{Gram}_{W,j}=8(j!)^2(N-j)!(N-j+1)! .
$$

At derivative level $k$ take the primary $v+u\,\delta v$ with $K_0v=0$, first coordinate of $v$ equal to one, $K_0\delta v=-K_1v$, and $\delta v$ orthogonal to $v$ in the tree metric. Together with derivatives of lower primaries these give the bases printed in [gram.log](gram.log). For example
$$
 v_{V_2}+u\,\delta v_{V_2}
 =\binom{1}{-2}+u(139/54-2L/3)\binom{1}{1},\qquad
 v_{W_1}+u\,\delta v_{W_1}
 =\binom{1}{-2}+u(11/6-L)\binom{1}{1}.
$$

Let $2j$ be the eigenvalue of $[-K/2,d]$ on the primary. It is $2+2k+uD_1/2$ on $V$ and $3+2k+uD_1/2$ on $W$, using the corresponding eigenvalue in $D_1$. For the primary norm $C$ with $4^k$ removed, the radial derivative norm with $4^{k+r}$ removed is
$$
 C\,r!(2j)_r,\qquad (2j)_r=\prod_{\substack{0\le i<r\\\mathrm{raising\ steps}}}(2j+i).
$$
Indeed $[-K/2,d^r]$ on the primary gives $r(2j+r-1)d^{r-1}$. The commutation rule follows from $[K,d]$ and translation. Distinct primaries here are orthogonal by dimension or spin, and a primary pairs to zero with a derivative by the $K$ Ward identity. For these highest-spin states a possible intrinsic $K$ image has dimension lower by one. All spin channels except the highest allowed lower level violate the free minimal twist of two gauge-invariant letters. Thus the collinear primary test suffices.

For reflection in the plane normal to $b$ at unit axial separation the matrix element between $d^r$ and $d^s$ descendants of the same primary is instead
$$
 4^k C\,(-2)^{r+s}(2j)_{r+s}.
$$
The reflected conjugate polarization is $-n$, and differentiating the separation at the first point gives a second minus sign. The aligned numerator is constant under the null shift since $(n,n)=0$, and the denominator gives the indicated rising factorial. This is the conformal two-point tensor evaluated away from its diagonal.

## 3. Determine the mixed norms without $S_1$

[clifford.log](clifford.log) gives $\rho(b)\overline{\xi_w}=-\bar\xi_w$ for the W2 direction in the opposite chirality file, and $\eta_w=\overline{\xi_w}$. At tree level $Q Z=2\psi$ and $\bar Q\psi=8dZ$. Reflection relates the two Poincaré directions. In the real representative the two-leg conditions of [W2](../n4/engine_w2/notes.txt#L124-L147) set $\theta^\xi_\perp=\theta^{\bar\xi}_\perp=\theta^\eta_\perp=77/24+L$. More explicitly the translation and dilation brackets fix the sums, and reflection exchanges the two Poincaré directions. The imaginary outer change cancels in the adjoint comparison.

For each $N,l=0,1,2$ use the axial reflection matrices, denoted by $G_b$ with the two levels as arguments, to solve
$$
 Q_N^{\mathsf T}G_{b,W}(N,l)+G_{b,V}(N,l+1)\bar Q_l=0
 \pmod{u^2}.
$$
All 24 entries are consistent. Their rank in the mixed norms is three. Writing $m$ for the order-$u$ coefficient relative to the tree primary norm gives
$$
\begin{aligned}
 m_{W_0}&=m_{V_0}+8L-27/4,\\
 m_{W_1}&=m_{V_2}-14L/3-193/108,\\
 m_{W_2}&=m_{V_2}+4L/3-5243/540.
\end{aligned}
$$
Insert [the scalar values](SCALAR.md#3-separated-normalization-and-scheme-conversion) for the specified subtraction. The first difference independently agrees with the earlier [direct line and triangle calculation](../n4/inner_product/gram1_graphs.md). The mixed entries are obtained from Ward equations with measured $K,Q,\bar Q,D$, not an independent evaluation of every mixed two-point integral.

Now use the **radial** matrices. [gram.py](gram.py) keeps the two scalar norms arbitrary in this test. Only at this step is the W2 special-supercharge block used. With $N=0,1,2$, the coefficients of $u$ in $Q_N^{\mathsf T}G_W+G_V S_N$ are respectively
$$
 \begin{pmatrix}0\end{pmatrix},\qquad
 \begin{pmatrix}0&0\end{pmatrix},\qquad
 \begin{pmatrix}0&0&0\\0&0&0\end{pmatrix}.
$$
The opposite sign, omission of the Gram correction and a shift of $S_1$ by $S_0$ all fail. This tests the adjoint relation with the sign of the actual W2 spinor, including both off-diagonal derivative columns.
