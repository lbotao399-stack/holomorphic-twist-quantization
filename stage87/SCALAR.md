# An ordinary BMHV antifield contact at every derivative order

[Strict split](README.md) · [Lift in Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L26-L54) · [Two-input symbol](../stage80/COVARIANT.md#1-pair-cut-in-the-unshifted-physical-theory) · [Independent checks](scalar.py)

## 1. Select the ordinary field block

Take zero rigid ghost. Use the Lorenz gauge of Paper I, with no matter fields in the gauge fermion. Keep arbitrary physical gauge and auxiliary backgrounds $V_\mu{}^A,D^A$ depending on the four physical coordinates, and set matter, fermions, ghosts, hatted fields and antifields to zero **after taking the BV derivatives**. Use canonical kinetic terms and no tadpoles. The scalar block of the Hessian is decoupled from gauge fluctuations there. Allow a gauge-invariant quadratic superpotential. Eliminating the scalar auxiliary pair by the Schur complement gives
$$
 -\bar F F-F\,\partial W-\bar F\,\partial\bar W
 =-(\bar F+\partial W)(F+\partial\bar W)
   +(\partial W)(\partial\bar W)
$$
with the paired matter slots in their original order. The shifted Gaussian has field-independent determinant. Denote the resulting squared mass endomorphism by $M^2$. For $m_{IJ}=\partial_I\partial_J W(0)$ and $\bar m^{IJ}=\partial^I\partial^J\bar W(0)$ it is $(M^2)^I{}_J=\bar m^{IK}m_{KJ}$.

On columns in the matter representation $\mathcal R$ use $\nabla_\mu=\partial_\mu-ig V_\mu{}^A t_A$. On rows use the dual action. For the hatted loop momentum $\hat k$ the ordinary scalar inverse is
$$
 \left(-\nabla^\mu\nabla_\mu+U+\hat k^2\right)^{-1},
 \qquad U=M^2+gD^A t_A .
$$
More generally the calculation applies to a decoupled scalar Hessian of this Laplace type. Use the short-time expansion with an infrared regulator for the ultraviolet coefficient, or infrared regular external data. No analytic assertion at zero external momentum in a massless infrared-divergent graph is needed.

At $x$ take the composite with even displacement $z^\mu$ as a formal variable,
$$
 \mathcal O(z)=\bar\phi^{\ddagger I}(x)
                   \left(e^{z^\mu\nabla_\mu}\bar\phi\right)_I(x).
$$
Taylor coefficients use the original exponential factorials and give symmetrized covariant derivatives. The antifield and the field are independent canonical slots. In particular a derivative of the dual row is not a lowered derivative of its complex conjugate.

## 2. Which marked graph remains?

Use minimal open subtraction on point labels, with no extra finite operator change. The calculation below is the indicated background coefficient of $D_0^{(1)}\mathcal O(z)$, where the subscript counts the rigid ghost power. It is a gauge BV coefficient at ghost number zero **from an input of ghost number minus one**. It is not the physical supersymmetry charge.

For $F=\bar\phi^{\ddagger I}$ the derivative in the integrated fields at fixed antifields is zero. Consequently its response and the pair counterterm $B_2(F,G)$ vanish for any $G$, including the dual row in the preceding insertion. Its value here and the classical variation of $F$ vanish on the chosen background. The dual row also vanishes. Hence only the two-input part survives. The mean-shift and bulk-cut terms of the [pair formula](../stage80/COVARIANT.md#1-pair-cut-in-the-unshifted-physical-theory) require the missing response of $F$. Equivalently the unvaried insertion is zero on the field integration graph at zero external antifields.

The difference in the scalar Euler derivative is
$$
 \{\mathcal E,\bar\phi^{\ddagger I}\}_d
 =\hat\nabla_m\hat\nabla^m\phi^I
 \quad\text{in its scalar linear part at this background}.
$$
This sign follows from $-\delta\mathcal E/\delta\bar\phi_I$. The hatted connection vanishes and the scalar fluctuation supplies $-\hat k^2$. At zero matter background varying the connection in the dual row leaves a zero matter factor. Thus its linearization is the dual parallel translate of the scalar fluctuation. The remaining marking of [equation (3)](README.md#2-put-the-regulator-in-the-bv-operator) gives precisely the kernel
$$
 -\hat k^2\left(-\nabla^\mu\nabla_\mu+U+\hat k^2\right)^{-1} .              \tag{1}
$$

For the varied-source subtraction the four-dimensional Euler derivative acting on the same inverse gives $-1+\hat k^2(-\nabla^2+U+\hat k^2)^{-1}$. With auxiliaries left in the matrix the $\bar F$ term in the Euler derivative implements the very same Schur complement. The identity term and each of its derivatives have a polynomial loop. The other term is finite by §3. Thus the combined open pole of this varied insertion vanishes on the specified coefficient. This reasoning uses the **full** covariant Euler derivative, including $U$. A derivative of only the kinetic term need not have zero pole. Independent finite source changes act as in [Stage 80](../stage80/COVARIANT.md).

## 3. Extract the exact coefficient

Let $K(t;x,y)$ be the four-dimensional scalar heat kernel for $-\nabla^2+U$, mapping the fibre at $y$ to that at $x$. Denote straight parallel transport in the same direction by $a_0(x,y)$. The local expansion used for pole extraction is specified by
$$
 K(t;x,y)=(4\pi t)^{-2} e^{-(x-y)^2/(4t)}
 \left(\sum_{\substack{0\le j\le l\\\mathrm{heat\ coefficients}}}
             t^j a_j(x,y)+\text{remainder of order }t^{l+1}\right).
$$
The formula is used in the Taylor expansion about coincidence at any required finite order, taking $l$ large enough also for differentiated remainders. The transport equations obtained by the heat equation are
$$
 \begin{aligned}
 (x-y)^\mu\nabla_\mu a_0&=0,\qquad a_0(y,y)=1,\\
 (j+(x-y)^\mu\nabla_\mu)a_j&=(\nabla^\mu\nabla_\mu-U)a_{j-1},\qquad j\ge1.
 \end{aligned}                                                        \tag{2}
$$
Parallel transport to the base point and divide the part homogeneous of degree $r$ in $x-y$ by $j+r$. This is a polynomial recursion on jets. All matrix products are ordered.

On the dual row at $y=x+z$ the transport multiplies by $a_0(y,x)$. In $d=4-2\epsilon$ dimensions the hatted Gaussian with the marking of (1) is exactly
$$
 \int\frac{d^{\,d-4}\hat k}{(2\pi)^{d-4}}
     (-\hat k^2)e^{-t\hat k^2}
 =\partial_t(4\pi t)^\epsilon
 =\frac{\epsilon}{t}(4\pi t)^\epsilon .
$$
After multiplication by $K(t;x,x+z)$ the Taylor coefficient with $k$ powers of $-z^2/4$ and heat index $j$ has lower-end integral $\epsilon\int_0^1 t^{\epsilon+j-k-3}\,dt=\epsilon/(\epsilon+j-k-2)$ by continuation. Only $j=k+2$ remains. Here $z^2=\bar g_{\mu\nu}z^\mu z^\nu$. In particular this integral is a computation in **ordinary BMHV** using proper time for the scalar inverse. The result, with restriction to §1 understood, is
$$
 \boxed{\displaystyle
 D_0^{(1)}\mathcal O(z)\big|_{\rm background}=
 \frac{1}{16\pi^2}
 \sum_{\substack{k\ge0\\\mathrm{Gaussian\ Taylor\ orders}}}
   \frac{(-z^2/4)^k}{k!}
   \operatorname{tr}_{\mathcal R}
   \big(a_{2+k}(x,x+z)a_0(x+z,x)\big).}                                  \tag{3}
$$
At degree $r$ only $k\le\lfloor r/2\rfloor$ can enter. If $z^\mu\nabla_\mu=z^{\dot a}\nabla_{+\dot a}$, then $z^2=0$ identically. The full tower requires only the transported $a_2$, even for noncommuting gauge backgrounds.

## 4. Diagonal and mass checks

Let $\Omega_{\mu\nu}=[\nabla_\mu,\nabla_\nu]$ on columns. Fix radial gauge about $y$ for (2), put $r=x-y$ and write $\nabla_\mu=\partial_\mu+\mathcal A_\mu$. Then
$$
 a_0=1,\qquad
 \mathcal A_\mu(y+r)=\int_0^1 u\,r^\nu\Omega_{\nu\mu}(y+ur)\,du,\qquad
 a_1(y,y)=-U(y).
$$
The radial formula follows by differentiating $u\mathcal A_\mu(y+ur)$ using $r^\nu\mathcal A_\nu=0$. At $r=0$ the connection and its divergence vanish. The traced second derivative of the divergence vanishes as well, by contraction of symmetric derivatives against the antisymmetric curvature. The second derivative with contracted derivative slots of $\mathcal A_\mu\mathcal A^\mu$ equals $\Omega_{\mu\nu}\Omega^{\mu\nu}/2$ there, from the two linear terms. The quadratic Taylor coefficient of $a_1$ has denominator three by (2). Therefore
$$
 \begin{aligned}
 [\nabla^2 a_1]&=-\tfrac13\nabla^2U+\tfrac16\Omega_{\mu\nu}\Omega^{\mu\nu},\\
 [a_2]&=\tfrac12 U^2-\tfrac16\nabla^2 U
                       +\tfrac1{12}\Omega_{\mu\nu}\Omega^{\mu\nu}.
 \end{aligned}
$$
Brackets in these two lines mean coincidence. On $U$ the connection acts by commutator. In particular at $z=0$ the pure curvature term of (3) is
$$
 -\frac{g^2}{192\pi^2}\operatorname{tr}_{\mathcal R}(t_A t_B)\,
      f_{\mu\nu}{}^A f^{\mu\nu B}.
$$
The Laplacian of $U$ is retained for a point insertion even under the trace.

For one free massive pair with $U=M^2$ the constant scalar squared mass, $a_j=(-M^2)^j/j!$. The coefficient at zero displacement also follows directly from
$$
 \begin{aligned}
 -\mu^{2\epsilon}\!\int\frac{d^d k}{(2\pi)^d}
        \frac{\hat k^2}{k^2+M^2}
 &=\frac{d-4}{d}
   \frac{\mu^{2\epsilon}(M^2)^{d/2}}{(4\pi)^{d/2}}
       \Gamma(1-d/2)
 \ \longrightarrow\ \frac{M^4}{32\pi^2}.
 \end{aligned}
$$
The scaleless integral of $1$ was removed before using the massive tadpole. For a flat connection, using $\partial_z^2 (z^2)^k=4k(k+1)(z^2)^{k-1}$, (3) gives at every integer $j\ge0$
$$
 D_0^{(1)}\big(\bar\phi^\ddagger(\partial^\mu\partial_\mu)^j\bar\phi\big)
       \big|_{\rm vacuum}=\frac{(M^2)^{j+2}}{16\pi^2(j+2)} .
$$
The source-independent bulk defect alone is zero in this free example. The contact is the finite difference between the continued and the lifted Euler equation. It does not produce an anomaly in the physical charge.
