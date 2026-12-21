# The local Ward and transport columns at one loop

[Family line signs](../stage45/GAUGE.md#1-which-marked-lines-compute-transport) · [Background formula](GAUSSIAN.md) · [Evaluation on jets](RADIAL.md)

## 1. Which cut remains after the subtraction?

Work on either interval of the physical gauge path, with $dt$ on the left. The even family propagator is $P=P_t+dt\,B_t$ and the BV pairing is $\widetilde K_\ell=K_\ell-dt\,R_t(\ell)$. Use $K$ for the canonical pairing at time zero. The cut line below is
$$
 U=\widetilde K_\varepsilon-K.
$$
It represents the difference between the resolved contact and the classical vertex contraction. For matrix products with an odd line place an auxiliary odd test on its left, take the ordinary even graded calculation, then extract the test on the left. In particular $\Delta_{\widetilde K_\varepsilon}I=\operatorname{STr}(\widetilde K_\varepsilon I'')/2$ with this ordering. All variations of the inputs are even after right polarization.

Denote the classical interaction by $I$ and its one-loop counterterm by $C=C_\varepsilon(I)$. Let $D_0(I)=M I+\{I,I\}_K/2$. In this calculation $D_0,D_1$ denote **loop orders of the local master field**, before taking its source derivative. Hold $I$ constant under $\partial_t$ and omit independent positive-loop interactions for now. Commuting $M+dt\,\partial_t+\hbar\Delta_{\widetilde K_L}$ through the heat exponential gives the bare vector
$$
 (M+dt\,\partial_t)(I+\hbar C)
 +\tfrac12\{I+\hbar C,I+\hbar C\}_{\widetilde K_\varepsilon}
 +\hbar\Delta_{\widetilde K_\varepsilon}(I+\hbar C).
$$
To compute the new term subtract $(1+\hbar\,dC_I)D_0(I)$ **inside the same tangent**. Here $dC_I$ differentiates the prescription in its vertex argument. The remaining tree insertion and one-loop vertex are
$$
\begin{aligned}
 E&=\tfrac12\{I,I\}_{U},\\
 L_1&=(M+dt\,\partial_t)C+\{I,C\}_{\widetilde K_\varepsilon}
       +\Delta_{\widetilde K_\varepsilon}I-dC_I D_0(I).
\end{aligned}                                                         \tag{1}
$$
This step subtracts the counterterm of the varied operator as well as its ordinary loop dressing.

At $V=I''(y)$, $G=(1-PV)^{-1}P$, the one-loop contraction of (1) follows from [the insertion formula](GAUSSIAN.md#1-the-unmarked-and-the-marked-functional):
$$
 L_1(y)+\tfrac12\operatorname{STr}(G E''(y))
      +\langle R_\varepsilon'(y),G E'(y)\rangle .                     \tag{2}
$$
Here $R_\varepsilon$ with no $t$ subscript is the **subtracted ring functional** of GAUSSIAN §2. On smooth field arguments $U I'(y)$ tends to zero in every derivative, since $e^{-\varepsilon q^2}-1$ is the difference of an approximate identity and the identity, and $R_t(\varepsilon)$ has the explicit factor $\varepsilon$. Thus $E'=V U I'$ tends to zero and the last term of (2) vanishes by the same subtracted estimate. The Hessian has two terms:
$$
 E''=V U V+I'''[U I'] .
$$
The second term together with $\{I,C\}_{U}$ in (1) gives exactly
$$
 \tfrac12\operatorname{STr}(G I'''[U I'])+\langle C',U I'\rangle
       =\langle R_\varepsilon',U I'\rangle\ \longrightarrow\ 0 .
$$
The separate summands can have nonzero finite parts. This cancellation is why the power divergences on a moving external argument cannot first be set to zero.

Undo the external tree dressing by $x=y-P I'(y)$ and rename the argument $y$. In the minimal prescription the other terms linear in $C$ are purely singular. With $\operatorname{FP}$ denoting the coefficient of $\varepsilon^0(\log\varepsilon)^0$ in the chosen heat subtraction,
$$
 \boxed{\displaystyle
 D_1(I)=\tfrac12\operatorname{FP}\operatorname{STr}
  \big(\widetilde K_\varepsilon V+ U V G V\big).}                       \tag{3}
$$
Locality and independence of $L$ follow also from [the general sourced identity](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection). If $C$ includes a finite functional $C_{\rm fin}$, add
$$
 d(D_0)_I C_{\rm fin}+dt\,\partial_t C_{\rm fin}
      -d(C_{\rm fin})_I D_0(I).
$$
Differentiate this correction on sources too. An independently specified bulk $I_1$ adds $d(D_0)_I I_1$ to the field and $\{I_1,\mathcal O\}_K$ to the ordinary column. Prescribed one-form inputs are included by taking the full form-valued interaction.

## 2. Open the ring at the composite

At fixed background put $L_P=(1-PV)^{-1}$ and $L_P^{\mathsf T}=(1-VP)^{-1}$. The resolvent identity gives
$$
 \delta G=G\,\mathcal O''\,G,\qquad
 \delta(V+VGV)=(1+VG)\mathcal O''(1+GV).
$$
Taking the derivative of (3) yields an expression on **every** point jet with its test,
$$
\boxed{\displaystyle
 d(D_1)_I\mathcal O=
 \tfrac12\operatorname{FP}\operatorname{STr}
 \left[\mathcal O''
 \left(\widetilde K_\varepsilon+L_P U L_P^{\mathsf T}-U\right)\right].} \tag{4}
$$
Evaluate the difference $L_P U L_P^{\mathsf T}-U$ as the series containing at least one ordinary or family propagator. This avoids the undefined trace of the canonical delta by itself. The formula includes an ordinary short cut between two complete background responses, minus its zero-time version. The subtraction arises from the lower classical Ward insertion. Both sides of the cut contain all ordered powers of the physical background.

For example on a constant bulk input, the one-form coefficient of $L_P U L_P^{\mathsf T}$ is the sum of three insertions, read with $dt$ on the left after forming the products:
$$
 \begin{aligned}
 &L_{P_t}(-dt\,R_t(\varepsilon))L_{P_t}^{\mathsf T},\\
 &L_{P_t}(dt\,B_t)V L_{P_t}(K_\varepsilon-K)L_{P_t}^{\mathsf T},\\
 &L_{P_t}(K_\varepsilon-K)L_{P_t}^{\mathsf T}V(dt\,B_t)L_{P_t}^{\mathsf T}.
 \end{aligned}
$$
Moving $dt$ across the odd cut changes sign. Use all three terms. The zero-form and one-form columns of (4) are $s_{1,t}$ and $u_{1,t}$ for the minimal bare input at zero positive-loop bulk order. In flat elementary field coordinates the new primitive term kills every affine operator. For a nonlinear coordinate, even a single covariant derivative, the Hessian contributes.

## 3. The integrated sign

For the local master field $D^t+dt\,A^t$ solve $\dot I_t=-A^t(I_t)$. The tangent propagates by $\dot{\mathcal T}_t=-d A^t_{I_t}\mathcal T_t$. In particular with superscripts denoting loop order the endpoint inputs for the split calculation are
$$
\begin{aligned}
 I_S^{(0)}&=I,\qquad
 I_S^{(1)}= I_{\rm std}^{(1)}-\int_{\rm path}[dt]D_1(I),\\
 \mathcal O_S^{(0)}&=\mathcal O,\qquad
 \mathcal O_S^{(1)}=\mathcal O_{\rm std}^{(1)}
   -\int_{\rm path}[dt]d(D_1)_I\mathcal O .
\end{aligned}
$$
Here $\int_{\rm path}[dt]$ means integrate the coefficient with respect to $t$ from zero to one on each successive segment. Use the finite correction of §1 in a nonminimal chart. The two negative signs follow by differentiating the same bulk flow. Changing the path direction changes both.
