# The two orders of heat evolution and gauge transport

[Gauge homotopy](GAUGES.md) · [Finite checks](transport.py) · [Endpoint projection](../stage81/README.md#3-local-output-including-overlapping-subtractions)

## 1. Follow the renormalized action on the whole interval

Use the [Stage 45 heat signs](../stage45/GAUGE.md#1-which-marked-lines-compute-transport). The local family master field is $dt\,\partial_t+D^t+dt\,A^t$. Choose its solution $I_t$ with zero input one-form part, $\dot I_t=-A^t(I_t)$. The effective interaction on the same family is
$$
 \widetilde W_L(I_t)=W_t+dt\,\Theta_t
 =\hbar\log\lim_{\varepsilon\downarrow0}
       e^{\hbar\partial_{P_t+dt\,B_t}}e^{(I_t+C_\varepsilon(I_t))/\hbar}.
$$
Here $W_t,\Theta_t$ depend on $L$. $\Theta_t$ is the sum with one family mark, including the one-form component of the action subtraction. Let $R=R_t(L)$ be the upper boundary kernel, so $\widetilde K_L=K_L-dt\,R$. For the even Wick pairing by $R$ define its cross term on a product by
$$
 B_R(F,G)=\partial_R(FG)-(\partial_R F)G-F\partial_R G .
$$
The scale differential on one insertion at fixed $t$ is $s_{t,L}=M+\hbar\Delta_{K_L}+\{W_t,-\}_{K_L}$. Taking the one-form term of the master equation and its tangent gives
$$
\begin{aligned}
 \dot W_t&=s_{t,L}\Theta_t+\hbar\partial_R W_t+\tfrac12 B_R(W_t,W_t),\\
 u_{t,L}&=-\hbar\partial_R-B_R(W_t,-)+\{\Theta_t,-\}_{K_L}.
\end{aligned}                                                         \tag{1}
$$
In the first line the term $-s_{t,L}\Theta_t$ on the left results from passing the odd differential through $dt$. In the second line the operator on insertions is $dt\,\partial_t+s_{t,L}+dt\,u_{t,L}$. This follows directly by normalizing the differential on exponentials by $e^{-\widetilde W_L/\hbar}$. The upper heat mark and the marked bulk both enter the effective transport.

## 2. The chain homotopy on every input

Let $s_t=d(D^t)_{I_t}$, $u_t=d(A^t)_{I_t}$. Write $T(b,a)$ and $T_L(b,a)$ for the respective ordered exponentials of $-u_t$ and $-u_{t,L}$ from $a$ to $b$. Their inverses reverse the endpoints. The source tangent of the renormalized family has two parts,
$$
 d\widetilde W_{L,I_t}(\mathcal O)
 =\mathcal O[L]_t+dt\,h_{t,L}\mathcal O.
$$
This is a graph definition of $h_{t,L}$ with all action and operator counterterms. For example it is the $dt$ derivative of [GAUSSIAN (2)](../stage82/GAUSSIAN.md#1-the-unmarked-and-the-marked-functional) through one loop. One must also vary its background $y$. The odd part at tree level need not be zero.

The local-to-scale chain identity for this tangent has $dt$ coefficient
$$
 \partial_t dW_{L,I_t}
 +u_{t,L}dW_{L,I_t}-dW_{L,I_t}u_t
 =s_{t,L}h_{t,L}+h_{t,L}s_t .
$$
In particular the derivative on the left includes the motion of the interaction. Sandwich by $T_L(1,t)$ and $T(t,0)$. The entire left side becomes a derivative of that product. Thus
$$
\boxed{\begin{aligned}
 dW_{L,I_1} T(1,0)-T_L(1,0)dW_{L,I_0}
     &=s_{1,L} H_L+H_L s_0,\\
 H_L &=\int_0^1 T_L(1,t)h_{t,L}T(t,0)\,dt .
\end{aligned}}                                                        \tag{2}
$$
The subscripts 0 and 1 on $I,s$ denote endpoints in this section. To concatenate two intervals add the first homotopy followed by the second effective transport to the second homotopy preceded by the first local transport. Both interior terms cancel. At the split endpoint compose (2) with the scale projection of [Stage 81](../stage81/README.md). Its square with heat evolution commutes exactly. The same holds for the dressed standard endpoint by [the shear identity](../stage81/DRESS.md#2-sum-over-the-quadratic-supersymmetry-vertices).

## 3. Collision coefficients

For a full labelled source perturbation $X$ center the local field and its transport by subtracting their values at $I_t$. Denote the resulting functions by $S_t(X)$ and $A_t(X)$. At scale $L$ center at $W_t+dt\,\Theta_t$ and write $Y$ for the effective perturbation. The corresponding maps are
$$
 S_{t,L}(Y)=s_{t,L}Y+\tfrac12\{Y,Y\}_{K_L},\qquad
 A_{t,L}(Y)=u_{t,L}Y-\tfrac12 B_R(Y,Y).
$$
The $\Theta_t$ in (1) stays fixed at the base solution when defining this vector field on $Y$. The difference of the sourced and unsourced effective interactions has the expansion
$$
 \widetilde W_L(I_t+X)-\widetilde W_L(I_t)=r_t(X)+dt\,h_t(X).
$$
Inserting it in the family identity gives
$$
 \partial_t r_t+A_{t,L}(r_t)-d(r_t)_X A_t
   =d(S_{t,L})_{r_t}h_t+d(h_t)_X S_t.
$$
Use the **nonlinear** flows of $-A_t,-A_{t,L}$, denoted here by the same $T,T_L$ before linearization. Put
$$
 Y_t=r_t(T(t,0)X),\qquad
 F_t(X)=T_L(1,t)Y_t,\qquad
 K_t(X)=d(T_L(1,t))_{Y_t}\,h_t(T(t,0)X).
$$
The chain rule and the flow intertwining equations give
$$
 \partial_t F_t=d(S_{1,L})_{F_t}K_t+d(K_t)_X S_0 .
$$
In this calculation the second derivative of the endpoint transport acting on $h_t$ and the effective master field occurs on both sides by differentiation of the intertwining identity. Equivalently $F_t+dt\,K_t$ is a homotopy of the whole sourced maps. Its endpoints give the two orders in (2). Extracting any product of independent right tests includes their partitions and collision counterterms. Integrating only the one-label tangent would not give those nonlinear terms.

## 4. Nonzero contact already in the free chiral theory

Take $\mathcal O_m=\bar\phi(-\partial^2)^m\phi$ at a point for the Euclidean Laplacian, and replace $\phi$ by $\psi_-$ to form $\mathcal O'_m$. Work at vanishing interactions. With $N=i\sqrt2$ the local differential sends $\mathcal O_m$ to $-N\mathcal O'_m$. The [actual matrices](../stage45/lines.log) give $P_t$ numerator $1-t$, upper $-R_t(L)$ numerator $L$, and $B_t(\bar\phi,\psi_-)$ numerator $-Nq^2/2$ on the first interval. The second interval contributes zero. The Gaussian moment is
$$
 \int\frac{d^4q}{(2\pi)^4}(q^2)^m e^{-\ell q^2}
 =\frac{(m+1)!}{16\pi^2\ell^{m+2}}.
$$
Subtract the lower pole on the ordinary and one-form graphs. In units $\hbar/(16\pi^2 L^{m+1})$ the scalar component of $dW_{L,I_t}\mathcal O_m$ is $-(1-t)m!$, that of $u_{t,L}\mathcal O_m$ is $(m+1)!$, and
$$
 h_{t,L}\mathcal O'_m=\frac{N(m+2)!}{2(m+1)}
$$
in the same units. The local transport is trivial. Hence the scalar component on the left of (2) is $m!+(m+1)!$, while the right gives $-N^2(m+2)!/(2(m+1))=(m+2)m!$. Omitting the upper boundary or the one-form subtraction fails this comparison.

For any polynomial in undifferentiated $\bar\phi,\phi$ let $\partial_{\bar\phi}\partial_\phi$ contract one pair in the unit kinetic metric. Put $a=\hbar/(16\pi^2L)$. On that polynomial the left side of (2) is
$$
 1-e^{-2a\partial_{\bar\phi}\partial_\phi}.
$$
Indeed the standard dressing and effective transport both supply the same exponential with coefficient $-a$. On the right the variation can replace any $\phi$ by $-N\psi_-$, the one-form line pairs it with a $\bar\phi$, and the other pairs are ordinary. The result is
$$
 2a\partial_{\bar\phi}\partial_\phi
 \int_0^1 e^{-2(1-t)a\partial_{\bar\phi}\partial_\phi}dt
 =1-e^{-2a\partial_{\bar\phi}\partial_\phi}.
$$
This gives a finite-scale homotopy with every loop degree already on free composites.
