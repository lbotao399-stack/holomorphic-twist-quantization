# A local calculation of the ordinary one-loop pair

[The two cuts](COVARIANT.md#1-pair-cut-in-the-unshifted-physical-theory) · [Independent shifted-momentum rule](../stage52/POLE.md#2-radial-equation)

## 1. Invert a differential operator once

At the insertion $x$ write $D_\Phi F^\sharp[v]=(L_F v)(x)$, with $L_F$ the linear differential operator from [the covariant derivative formula](COVARIANT.md#2-every-derivative-on-an-incoming-letter). Its graded transpose sends the delta at $x$ to the variational covector. Put $A=D_\Phi^2 S_0$ and $G_d=A^{-1}$ in the original BMHV gauge. The diagonal kernel of
$$
 L_F G_d L_G^{\mathsf T}
$$
gives the unmarked connected response. For the marked part use the diagonal kernel of
$$
 \boxed{\displaystyle
 L_{\mathfrak E_\sharp(F)}G_d L_G^{\mathsf T}
 +L_{\mathfrak E_\sharp(G)}G_d L_F^{\mathsf T}
 -L_F G_d(D_\Phi^2\Delta_0)G_d L_G^{\mathsf T}.}
$$
Here $L_{\mathfrak E_\sharp(F)}$ differentiates the **whole** operator defect in the integrated fields. Keep the valued slots in the order of the even tests. For the master Hessian the pairing is $D_\Phi^2\Delta_0[\eta_F,\eta_G]$.

On a plane wave $e^{ik\cdot x}$ move the exponential to the left. If $a,b$ are the resulting symbols, composition has symbol
$$
 (a\# b)(x,k)=
 \sum_{\substack{\alpha\\\text{multi-indices of derivatives}}}
  \frac{(-i)^{|\alpha|}}{\alpha!}
   (\partial_k^\alpha a)(x,k)(\partial_x^\alpha b)(x,k).
$$
This follows by expanding $a(x,k-i\partial_x)b(x,k)$. Matrix order is unchanged. Compute the inverse from $a\#\sigma(G_d)=1$ starting with the gauge-fixed free inverse. Equivalently expand in the background part of $A$ and compose in this rule. Use the full matrix including algebraic and fermionic blocks. At a fixed coefficient only finitely many derivative orders enter the term of degree $-4$ in $k$.

Explicitly, if the free inverse has assigned degrees $\Delta_i+\Delta_j-4$ between conjugate field dimensions $\Delta_i,\Delta_j$, the Hessian entry has degree $4-\Delta_i-\Delta_j$. Background fields and their derivatives lower this degree by their dimensions, after keeping the dimensions of the couplings. Filter higher-derivative terms by their formal coefficients. For a more general free matrix one can work at fixed interaction monomial from the outset. An inverse factor then has a rational free symbol and no infinite subseries with increasing background valence occurs. The construction requires no normal ordering of noncommuting covariant derivatives.

## 2. Why degree minus four

Use off-shell external data or separate the ultraviolet part of the loop by a smooth radial cutoff before a Taylor expansion. In $d=4-2\epsilon$ a homogeneous symbol of degree $j$ gives a radial factor $r^{j+3-2\epsilon}dr$. Only $j=-4$ has a pole at zero regulator. The large-momentum integral starting at a fixed positive radius $R$ gives the factor
$$
 \frac{2\pi^{d/2}}{(2\pi)^d\Gamma(d/2)}
 \frac{R^{-2\epsilon}}{2\epsilon}.
$$
The coefficient of $1/\epsilon$ is $1/(16\pi^2)$. All lower-momentum pieces of an evanescent term vanish on projection in the absence of an infrared pole. The same is true of terms of other radial degrees after continuation. For an unmarked inverse this argument supplies its pole only.

Average the coefficient on a unit sphere with the full continued metric. Odd powers vanish. For $2j$ factors the average is the sum of the metric products for all pair partitions divided by
$$
 d(d+2)\cdots(d+2j-2).
$$
Indeed rotational covariance leaves the symmetric metric power and tracing two slots gives the recursion factor $d+2j-2$. Only after this operation trace the hatted indices with $\hat g^m{}_m=d-4$ and use the continued Clifford relations. For example for external four-dimensional indices $\mu,\nu$,
$$
 \begin{aligned}
 \langle\hat k^2\rangle_{|k|=1}&=\frac{d-4}{d},\\
 \langle\hat k^2\bar k_\mu\bar k_\nu\rangle_{|k|=1}
 &=\frac{d-4}{d(d+2)}\bar g_{\mu\nu}.
 \end{aligned}
$$
Consequently the ultraviolet integrals with numerator $-\hat k^2$ over $(k^2)^3$ and numerator $-\hat k^2\bar k_\mu\bar k_\nu$ over $(k^2)^4$ give respectively $1/(32\pi^2)$ and $\bar g_{\mu\nu}/(192\pi^2)$ at order $\epsilon^0$. These numbers multiply the actual vertex and line tensors. They do not replace the spinor algebra.

## 3. Counterterm and projection

Apply the radial pole rule to the first operator in §1 to obtain $-B_2$ for open minimal subtraction. For its variation use the full continued bracket with the resulting open tensor, **including** terms that vanish in four dimensions before multiplying a pole. Apply the radial rule through the finite coefficient to the sum in the box in §1. Its physical nonlocal part is zero because the two defects vanish in the physical limit at fixed noncoincident points. Combine with the last line of [the pair formula](COVARIANT.md#1-pair-cut-in-the-unshifted-physical-theory). In a prescribed finite source convention add the commutator of the finite difference.

The signs in the earlier [component engine](../stage52/POLE.md#1-restriction-after-the-physical-wick-expansion) use its $e^{S/\hbar}$ convention. Here $A$ is the Hessian of the action in $e^{-S/\hbar}$. Changing just the sign of a gauge or Yukawa interaction is not a conversion of conventions.
