# The two scalar primary norms from the graphs

[Code](scalar.py) · [Output](scalar.log) · [Matrices](MATRICES.md) · [Scalar self-energy calculation](../n4/inner_product/gram1_graphs.md#3-local-constants)

Use $U=g^2 N/(16\pi^2)=-2u$ of the earlier Gram calculation, the W2 quadratic finite term [in the gauge channel only](../n4/engine_w2/notes.txt#L22-L28), minimal operator subtraction, and length unit $\ell$ for the heat cutoff. Report the relative correction at separation $\ell$. The field $Z=A_8+iA_9$ is the polarization in W2. The primaries of interest are $\operatorname{tr}ZZ$ and the spin-two primary whose leading part is $\operatorname{tr}(ZD_n^2Z-2D_nZ D_nZ)$, with $D_n$ the covariant derivative in a null direction $n$. The first-order change of primary in [MATRICES](MATRICES.md) is a descendant.

Choose null $n,m$ with $c=(n,m)\ne0$, and Fourier momentum $p$ perpendicular to both. All total derivatives along either polarization drop out. In particular the spin-two insertion is exactly $-3\operatorname{tr}(D_n Z D_n Z)$ in this projection. The factor $-3$ cancels in the relative norm.

## 1. Dimensionally reduced graphs

Write $D=4-2\epsilon$, $h=D/2$. For loop momenta $k,l$ temporarily display the five inverse lines as
$$
 A=k^2,\quad B=(p-k)^2,\quad C=l^2,\quad D'=(p-l)^2,\quad E=(k-l)^2 .
$$
In numerators write $k_n=(n,k)$ etc. A bubble with denominators $A^\alpha B^\beta$ and numerator $k_n^j k_m^j$ has integral
$$
 (4\pi)^{-h} j!(c/2)^j(p^2)^{h+j-\alpha-\beta}\,G_j(\alpha,\beta),\qquad
 G_j(\alpha,\beta)=
 \frac{\Gamma(\alpha+\beta-h-j)\Gamma(h+j-\alpha)\Gamma(h+j-\beta)}
      {\Gamma(\alpha)\Gamma(\beta)\Gamma(2h+2j-\alpha-\beta)} .
$$
Shift by the Schwinger mean along $p$. The only pairings are the $j!$ cross contractions between $n$ and $m$, giving the displayed beta integral. Strip the factor $c^2/2$ for spin two and the common momentum powers in what follows. The tree graph gives $G_2(1,1)$.

* **Two scalar lines.** The gauge numerator $(k-2p)^2$ and the spin trace $8k\cdot(k-p)$ reduce to $(2-4)p^2$ times the ordinary bubble after dropping scaleless integrals. The relative coefficient for two lines is $-4$ multiplying $G_0(1,1)G_2(1,1+\epsilon)$.
* **Quartic scalar.** Its colour and polarization give $+1$ in $U$ units as in [the explicit colour calculation](../n4/inner_product/gram1_graphs.py#L113-L155). In spin two each side is a bubble with two copies of the same null direction, hence zero.
* **Gluon exchange.** Two scalar vertices and the antisymmetric colour contraction give the numerator
$$
 - (k+l)\cdot(2p-k-l)\,k_n^2 l_m^2
 =(A+B+C+D'-E-2p^2)k_n^2 l_m^2 .
$$
The $E$ cancellation gives zero as for the quartic. Each of the four outer cancellations produces the nested bubble above with multiplier
$$
 r=\frac{B(3-\epsilon,1-\epsilon)}{B(1-\epsilon,1-\epsilon)}
 =\frac{2-\epsilon}{2(3-2\epsilon)} ,
$$
where $B$ with two arguments denotes the Euler beta function. This is the second moment of the shifted loop mean along the other momentum.
* **One connection at the insertion.** Antisymmetrizing the two scalar momenta in $2g\operatorname{tr}(\partial_n Z[A_n,Z])$ gives the difference of the momenta, $k_n-(p-l)_n=k_n+l_n$. The cubic action vertex gives $k_n+l_n$ again. The two Fourier derivatives give a minus sign. The two scalar assignments at the opposite insertion cancel the tree multiplicity two. Per end the integrand is
$$
 -2\frac{(k_n+l_n)^2 l_m^2}{A C D' E}.
$$
The mean fraction in the $A,E$ bubble has expectation $1/2$, giving $-2(2+r)$ per end. In particular the total coefficient of the nested bubble is $-4+4r-4(2+r)=-12$ exactly in $D$ dimensions.
* **Connections at both ends.** With scalar momenta $k,l$ and gluon momentum $p-k-l$, the direct and exchanged contractions give $2c k_n(k_m-l_m)$ over the three denominators. The $l$ bubble has mean $(p-k)/2$, giving $3c k_n k_m$ and hence $3G_0(1,1)G_1(1,\epsilon)$ after stripping. A same-end double connection would give $n^2$ or $m^2$. Tadpoles vanish after the massless subtraction.

For spin zero the four outer cancellations cancel the two line corrections. The $-E$ term cancels the quartic, and the remaining five-line scalar integral times $p^2$ is finite and independent of $p$ at $\epsilon=0$. It is a contact. Thus the separated DRED correction to the spin-zero norm vanishes.

## 2. The five-line integral

Let $J$ be the coefficient of the integral with numerator $k_n^2l_m^2$ and all five lines after stripping $c^2/2$, $(4\pi)^{-2h}$ and its power of $p^2$. Put the parameter of $E$ equal to one projectively. Let $x,y$ be the sums of the two parameters on the respective sides. The covariance denominator is $xy+x+y$. Two cross contractions give its inverse square. The fractions assigning $p$ to the second line of each side are uniform. At $\epsilon=0$ the mean external quadratic form in units of $p^2$ is
$$
 \frac{x+y}{2}-\frac{(y+1)x^2+(x+1)y^2}{3(xy+x+y)}
              -\frac{xy}{2(xy+x+y)}
 =\frac16\left(x+y+\frac{xy}{xy+x+y}\right).
$$
The common scale integral gives $\Gamma(-1+2\epsilon)$. Its projective residue integral is
$$
 \frac16\int_0^\infty\!\!\int_0^\infty
 \frac{xy}{(xy+x+y)^4}\left(x+y+\frac{xy}{xy+x+y}\right)dx\,dy
 =\frac16\left(\frac16+\frac16+\frac1{24}\right)=\frac1{16}.
$$
Indeed invert both variables to obtain the three convergent beta integrals on the positive quadrant. Thus $[J]_{\epsilon^{-1}}=-1/32$. The coefficient of this graph is $-2J$.

## 3. Separated normalization and scheme conversion

Use the physical primary tensor $[c-2(n,x)(m,x)/x^2]^2/(x^2)^\alpha$. Its Fourier coefficient at transverse $p$, omitting $c^2(p^2)^{\alpha-h}$, is
$$
 F(\alpha)=\pi^h2^{2h-2\alpha}\frac{\Gamma(h-\alpha)}{\Gamma(\alpha)}
       \left(1-\frac2\alpha+\frac{2}{\alpha(\alpha+1)}\right).
$$
The factors in parentheses result from the zero, one and two cross pairings in the Fourier Gaussian. This projection determines the physical separated norm by the conformal identity in [RADIAL](RADIAL.md). One may invert each homogeneous transverse term with the displayed $F$ at nonzero $\epsilon$. A finite term polynomial in momentum disappears because $1/F$ vanishes there at $\epsilon=0$. Descendants vanish identically in this projection. The order-$\epsilon$ tensor continuation cancels between the pole and its subtraction at the same leading dimension.

In the following Laurent coefficients strip the common power of $p^2$ at each order. Relative to the tree, the bare separated result in $U$ units at unit separation is
$$
 (4\pi)^\epsilon
 \frac{F(4-2\epsilon)}{F(4-3\epsilon)}
 \frac{-12G_0(1,1)G_2(1,1+\epsilon)
             +3G_0(1,1)G_1(1,\epsilon)-2J}{G_2(1,1)} .
$$
The tree residue is $1/60$. The nested double pole is $1/120$ with relative linear coefficient $147/20-2\gamma_{\rm E}$, where $\gamma_{\rm E}$ is Euler's constant. The last two terms in the numerator each give $1/(16\epsilon)$. Hence the pole is $-12$ and the finite coefficient is $2-12\log\pi-12\gamma_{\rm E}$. The coefficient of $\log(x^2/\ell^2)$ is $-12$ in $U$ units, giving $D_1=-48u$.

For the heat-minus-DRED difference use [the simplex rule](../n4/inner_product/gram1_graphs.md#3-local-constants). Write $b$ for the fraction on the exchanged line and $\min a$ for the least Schwinger fraction. The difference per scalar line is $-11/8+2\log2$ in $U$ units. At an exchange end the mean of $k_n$ is $b l_n$. The trace contraction gives $(2-\epsilon)b^2$ and the contraction against the linear numerator gives $2b(1+b)$. At a single connection the polynomial is $-2(1+b)^2$. The end corrections are therefore
$$
\begin{aligned}
 \int_{\Delta^2}(4b^2+2b)\log\min a+\int_{\Delta^2}b^2
   &=-53/54-(2/3)\log3,\\
 -2\int_0^1(1+b)^2\log\min(b,1-b)\,db
   &=173/36+(14/3)\log2 .
\end{aligned}
$$
The double-connection sunset has no separated UV subgraph. Restore $12\log(4\pi)$ in converting the pole convention, add both copies of each correction, and multiply by $-2$ for $u$ units. With $L=\log(3/2)$, the two relative norm coefficients are
$$
 m_{V_0}=\frac{27}2+4L,\qquad
 m_{V_2}=-\frac{745}{54}+\frac83 L-72\log2+24\gamma_{\rm E}.
$$
Here $m_{V_2}$ refers to the primary. A finite change of scalar wave or operator subtraction changes the absolute entries.
