# The nonzero triangle and its restoring vertex

[Exterior signs](cut_signs.py) · [Sign output](cut_signs.log) · [Momentum and Ward checks](triangle.py) · [Output](triangle.log)

## 1. The only bulk cut

Use the direct Hamiltonian of [PAIRING §2](PAIRING.md#2-rigidity-of-the-two-remaining-rows) with its factor $M_{\rm Pl}^2$. Put the divergence and dual gradient in the free differential. Each cubic vertex emits at most one dual line. All extra derivatives are holomorphic. At fixed Schwinger parameters holomorphic fluctuations never contract with each other. A derivative in the vertex is therefore evaluated on a stationary current, just like a derivative of an input. For any connected subgraph of $e$ edges, $v$ vertices and loop number $n=e-v+1$, the form bound for an uncut subgraph is $e\le2(v-1)-1$. Indeed all ordinary stationary forms annihilate the raised vertex potentials, and if all differences vanish so do all numerators. Thus $e\ge2n+1$. This suffices for ultraviolet convergence by the nested-sector bound in [Stage 42 §2](../stage42/eft/REDUCTION.md#2-why-opening-gives-exactly-one-spoke-per-vertex). Holomorphic derivative factors on stationary currents are uniformly bounded at fixed exterior momentum by the cut of the potential graph at any level between the endpoints.

For a hatted cut the bound is $e+1\le2(v-1)$. Its local coefficient can be nonzero only at $e=2n+1$ by the momentum degree, since all additional derivatives enter both counts equally. For a bulk graph $e\le v$ by the emitting slots. Thus $n=1$ and $e=v=3$. Two parallel edges have proportional forms, also zero when one carries the two-form cut. A self-edge has zero difference. This leaves a directed triangle. The scalar and vector fluctuations are triangular under the linearized vector action, so a loop cannot contain an off-diagonal $c\to h$ transition. In particular the external slots are all $c$.

## 2. Line and sign calculation

Use momenta as eigenvalues of derivatives. In the continued Euclidean frame let $z_{\dot\alpha}$ and $w_{\dot\alpha}$ be the plus and minus derivative symbols. They obey $z_{\dot1}w_{\dot2}-z_{\dot2}w_{\dot1}=\bar p^2$, with the Wick rotation of the metric in [PHYSICAL](PHYSICAL.md). Expand the superfields in the ordered two exterior generators of the minus directions. To track parity, use $(X,Y)=(c,b)$ or $(h,n)$, with $t=1$ or $0$ the parity of $X$ at degree zero. Suppress the vector identity. The kinetic cross term is $(-1)^{t+1}M_{\rm Pl}^2[(\bar\partial X)Y]_{\bar1\bar2}$. The Landau inverse on the one-form direction spanned by $z$ gives, omitting $\hbar/(M_{\rm Pl}^2 p^2)$,
$$
 P(X_{\bar\imath}(p),Y_0(-p))=-z_{\dot\imath},
 \qquad
 P(X_0(p),Y_{\bar\imath}(-p))=(-1)^t z_{\dot\imath}.
$$
In fact the two kinetic rows have the common determinant $w_{\dot1}z_{\dot2}-w_{\dot2}z_{\dot1}$ and exchanging an ordered odd Gaussian pair changes its sign. Here $\bar\imath$ labels a one-form component and $\dot\imath$ the corresponding spinor component. For an ordered exterior subset $A$ write $\theta^A$ for the product of its generators. The free variation from the differential $-\bar\partial$ is
$$
 Q X_A=(-1)^{|A|+1}
       [\theta^A]((\theta^{\bar1}w_{\dot1}+\theta^{\bar2}w_{\dot2}) X).
$$
In this component expression the generator and the derivative are paired in the chosen frame. The same rule holds for $Y$. Contracting the variation of $X_A(p)Y_B(-p)$ gives the physical contact matrix multiplied by $\bar p^2/p^2$. In order $0,1,2,12$ the contact matrix, stripping $M_{\rm Pl}^{-2}$, is
$$
 \begin{pmatrix}
 0&0&0&-1\\
 0&0&(-1)^{t+1}&0\\
 0&(-1)^t&0&0\\
 -1&0&0&0
 \end{pmatrix}.
$$
The missing contact is its multiple $-\hat p^2/p^2$. The internal free arrows anticommute with the contraction, hence produce no further cut.

In [cut_signs.py](cut_signs.py) the ordered vertex is external vector, incoming $X$, outgoing $Y$. For exterior subsets $E,A,B$ the component sign multiplying the coefficient of $\theta^E\theta^A\theta^B$ is
$$
 (-1)^{\,t+(1-|E|)|A|+(1-|E|+t-|A|)|B|}.
$$
Move the cut pair first, then the ordinary pairs, finally the three external coefficients in their prescribed order. The input parities are $1-|E|,t-|A|,1-t-|B|$ modulo two. This computes every Koszul sign, including the one for passing the odd cut through the external coefficients.

## 3. The loop moments

Label the external plus momenta $p_1,p_2,p_3$ with sum zero and corresponding polarizations $u_1,u_2,u_3$. The labels here denote the **two-component derivative symbols**. For cyclic order $1,2,3$ the incoming stationary symbols are
$$
 q_1=-(x+y)p_1-y p_2,\qquad q_2=q_1+p_1,\qquad q_3=q_2+p_2.
$$
The normalized resistances are $1-x-y,x,y$. The stationary equation is $(1-x-y)q_1+xq_2+yq_3=0$. After extracting the common exterior product of the external superfields and their area $p_{1\dot\alpha}\varepsilon^{\dot\alpha\dot\beta}p_{2\dot\beta}$, the three cut numerators of §2 are
$$
 (-1)^t(1-x-y,\ x,\ y).
$$
The sign from permuting odd external slots cancels the sign from reversing the area. [The component replay](cut_signs.log) includes both orientations and repeated exterior generators as zero controls. The hatted moment on each cut gives $+\epsilon$ times the inverse total resistance. The scale integral supplies $\Gamma(\epsilon)$, so after summing cuts the scalar factor is $1/(16\pi^2)$ times the simplex integral. There is no remaining Planck factor from three vertices and three pairings. In the Ward insertion of [BMHV §2](BMHV.md#2-local-sterile-continuation) the third exponential coefficient gives $-1/3!$ after removing the loop factor $\hbar$. The six assignments of three distinct external slots cancel $3!$. The resulting sign is positive for the vector and negative for the scalar.

For an incoming vector at vertex $i$, linearize $c^{\dot\alpha}\partial_{\dot\alpha}c^{\dot\beta}$ with the odd external coefficient placed first. The two terms give
$$
 A_i=(u_i^{\dot\alpha}q_{i\dot\alpha})\,1-u_i p_i^{\mathsf T}.
$$
The first term alone, as a scalar $u_i^{\dot\alpha}q_{i\dot\alpha}$, is the linearized action on the volume variable. The vector loop uses $\operatorname{tr}(A_3 A_2 A_1)$. Subtract the scalar product of the three scalar entries. Use
$$
 \int_0^1 dx\int_0^{1-x}dy\,x^j y^k=\frac{j!k!}{(j+k+2)!}.
$$
For a compact expression let $D_i=p_{i\dot\alpha}u_i^{\dot\alpha}$ and let
$$
 H=\sum_{\substack{(i,j,k)\\\text{cyclic orders of }(1,2,3)}}
 D_i(p_{j\dot\alpha}u_k^{\dot\alpha})(p_{k\dot\beta}u_j^{\dot\beta}).
$$
The mean of the two oriented integrals is
$$
 -\frac7{16}H-\frac3{16}D_1D_2D_3 .
$$
For instance, taking $p_1=(1,0),p_2=(0,1)$ and polarizations $(a,b),(c,d),(e,f)$ gives
$$
 \tfrac7{16}(acf+bce+bcf+bde)+\tfrac58(ad e+ad f).
$$
The letters here are scalar coefficients. All contractions in the trace after extracting the area are invariant under simultaneous linear frame changes on momenta and the contragredient on polarizations. This calculation with independent polarizations therefore gives the general answer by polynomial continuation.

## 4. Restoration, with its sign

Let $J_{\dot\alpha}{}^{\dot\beta}=\partial_{\dot\alpha}c^{\dot\beta}$ and define the following two-form coefficient built from the holomorphic derivatives of this matrix,
$$
 P=\varepsilon^{\dot\alpha\dot\beta}\left(
 7\operatorname{tr}\big((\partial_{\dot\alpha}J)(\partial_{\dot\beta}J)\big)
 +(\partial_{\dot\alpha}\operatorname{tr}J)
       (\partial_{\dot\beta}\operatorname{tr}J)\right).
$$
The polarizations of $(\operatorname{tr}J)P$ after removing the area are $14H+6D_1D_2D_3$. Thus the **sum** of the two orientations, including the scalar integral, is the one-loop breaking
$$
 -\frac{\hbar}{256\pi^2}\int d^4x\,
          [(\operatorname{tr}J)P]_{\bar1\bar2}.
$$
The nonzero coefficient is on the unconstrained fields. By the graded product rule $(s+\bar\partial)J=c^{\dot\alpha}\partial_{\dot\alpha}J+J^2$. The terms with an undifferentiated matrix from variation of the two differentiated matrices cancel by graded cyclicity. The variation of their derivative slots contributes $(\operatorname{tr}J)P$ by the two-dimensional alternating tensor. Hence
$$
 (s+\bar\partial)P=\partial_{\dot\alpha}(c^{\dot\alpha}P),\qquad
 (s+\bar\partial)(hP)=(\operatorname{tr}J)P+
                         \partial_{\dot\alpha}(c^{\dot\alpha}hP).
$$
[triangle.py](triangle.py) tests these two identities separately on the two trace structures before quotienting by total derivatives. Add to the direct action
$$
 \boxed{\displaystyle
 \frac{\hbar}{256\pi^2}\int d^4x\, [hP]_{\bar1\bar2}.}
$$
This cancels the triangle. The new vertex emits no line. A connected loop of bulk vertices needs at least one emission per vertex, so the new vertex occurs on no such graph. Its classical self-bracket is zero. This proves the direct bulk equation at every order in the specified prescription. Setting the divergence to zero at the beginning would hide both the nonzero unrestricted triangle and its primitive.
