# Dimensional continuation of the physical and reduced inverses

[Physical charge](PHYSICAL.md) · [Ward proof](WARD.md) · [Cut calculation](CUTS.md) · [Matrix checks](continuation.py) · [Output](continuation.log)

## 1. The continued gauge kernel

Use the Breitenlohner–Maison–'t Hooft–Veltman (BMHV) split in dimension $d=3-2\epsilon$, with loop momentum $p=\bar p+\hat p$. The metric traces are $3$ and $-2\epsilon$. Keep the alternating tensor and Pauli matrices physical. The odd-dimensional prescription needs an actual inverse for the Chern–Simons block. Continuing just its quadratic curl on a $d$-component connection would leave transverse hatted zero modes.

Undo the invertible level form on the output of the equations. Take the Landau multiplier paired by the same form. On the vector and multiplier the real symbol before the Fourier $i$ is
$$
 L(\bar p)=
 \begin{pmatrix}
 \varepsilon_{\mu\nu\rho}\bar p^\nu&-\bar p_\mu\\
 \bar p_\rho&0
 \end{pmatrix}.
$$
In this orthonormal three-frame the first and last matrix columns are understood as maps on the vector and scalar inputs, respectively. Explicitly $L(A,b)=(\bar p\times A-\bar p\,b,\bar p\cdot A)$. Thus $L^{\mathsf T}=-L$ and $L^2=-\bar p^2$. The physical Hessian on this block has inverse $iL(\bar p)/\bar p^2$ with the inverse form on the input. Retain the common Wick factor of the original quadratic action. The complex fermion pairing has the Pauli symbol up to its common kinetic coefficient. Its square after removing that coefficient is $\bar p^2$.

An algebraic implementation uses sterile partners. For an auxiliary positive integer number of extra directions act on their exterior algebra. Write $P$ for parity of the exterior degree and $e(\hat p),\iota(\hat p)$ for wedge with the metric dual of $\hat p$ and contraction by $\hat p$. Use the following Fourier matrices on the gauge and complex fermion blocks respectively:
$$
\begin{aligned}
 P\otimes iL(\bar p)+i\big(e(\hat p)-\iota(\hat p)\big)\otimes1,\qquad
 P\otimes(\bar p\cdot\sigma)+\big(e(\hat p)+\iota(\hat p)\big)\otimes1 .
\end{aligned}
$$
The first is skew under transpose at fixed momentum as required by momentum reversal. In the complex fermion Hessian the reverse block is fixed by the graded transpose. Since $P$ anticommutes with $e,\iota$, $e^2=\iota^2=0$ and $e\iota+\iota e=\hat p^2$, both matrices square to $p^2$. Invert by dividing the same matrices by $p^2$. Lift physical fields and vertices to exterior degree zero. The two-end compression of the inverse is the physical numerator divided by $p^2$. The numerator lost by composing the two compressed symbols instead of composing first is exactly $\hat p^2$. [The integer calculation](continuation.log) also tests this on real coordinate tuples.

This construction specifies a BMHV prescription by its **open lines**. Only degree-zero slots interact. Vacuum determinants of the sterile Gaussian cancel in the normalized exponential. No dimension of a continued exterior algebra occurs. After reducing the open products the remaining contractions are metric and momentum polynomials, with each hatted metric trace continued to $-2\epsilon$. Keep open hatted derivatives of counterterms until their attachments have been made. The ordinary scalar and ghost inverse denominators are $p^2$, and the algebraic auxiliary blocks keep their constant inverses. The rigid-ghost bilinears from the off-shell BV action and the gauge fermion are insertions, including derivatives of the inverse. At the single chiral charge the gauge-fermion cross term is linear in antighost and gaugino. Its repeated Gaussian contractions terminate by the missing ghost endpoint. More generally work to each finite order in the rigid variables. No three-index alternating tensor in a nonphysical direction is used.

## 2. Ward insertion and comparison

Use the unsubtracted physical contraction $P_d$ above. With the action convention $e^{-S/\hbar}$, let $Q_d$ denote the bracket with its full quadratic action and $\partial_{P_d}$ the Wick contraction operator. Write $\Delta_d$ for the canonical BV contraction. Before the physical projection the Ward calculation is that of [Stage 43 §3](../stage43/SOURCES.md#3-what-to-insert-in-bmhv). For an interaction $\mathcal V_d$ with independent test sources one contracts
$$
 \left(Q_d\mathcal V_d+\tfrac12\{\mathcal V_d,\mathcal V_d\}_d
       -\hbar\Delta_d\mathcal V_d\right)e^{-\mathcal V_d/\hbar}
 +\hbar^2\big([\partial_{P_d},Q_d]-\Delta_d\big)e^{-\mathcal V_d/\hbar}
$$
by $e^{\hbar\partial_{P_d}}$. This is $-\hbar Q_d$ of the full Wick exponential. The last commutator comes from the quadratic master defect. Taking the coefficient of the source also varies its lift and all counterterms. The compressed numerator of §1 alone is **not** the full untwisted insertion.

Use Taylor forests on compact tests, or nonexceptional Euclidean momenta for local coefficients. Replace $4$ by $3$ in the connected power count of [Stage 43 §1](../stage43/SOURCES.md#1-source-jets-and-ultraviolet-locality). For example the physical vector has dimension one, and its line has momentum degree $1+1-3=-1$. The scalar, spinor and ghost degrees agree with their inverse symbols. Collapse purely algebraic Gaussian lines before estimating. The proper-cluster Taylor remainder gains one more power than the integer divergence degree. Continued radial poles are local polynomials, including those multiplied by an evanescent tensor. An auxiliary infrared cutoff can be kept on large Schwinger parameters when computing these polynomials.

At separated clusters the physical compression of the renormalized Wick exponential factors into cluster exponentials with smooth cross contractions. Its physical linear differential on one such contraction gives only the canonical delta, zero between the supports. The terms with a remaining hatted contraction of regular clusters vanish on projection. Thus the first residual after subtracting lower Ward insertions is supported on the total diagonal. This gives the local master field $D_{\rm loc}$ exactly by [the polarized recursion](../stage43/SOURCES.md#2-local-master-field-from-separated-tests). Its square identity follows by applying the physical free differential twice **after** subtraction. It is unnecessary to square a continued supersymmetry transformation to zero. At finite heat endpoint the smooth tail is removed by its Wick inverse.

For two continuations with the same physical free pairing the same induction gives a local change $Z$ of the full interaction,
$$
 \mathcal Z'=\mathcal Z\circ Z,\qquad
 dZ_{\mathcal V}D'_{\rm loc}(\mathcal V)=D_{\rm loc}(Z(\mathcal V)),
$$
where $\mathcal Z$ denotes a renormalized Wick exponential. In particular a finite vertex arising from an evanescent change multiplying a pole is included in $Z$. Its derivatives act on every contact of several local operators. A prescribed minimal subtraction output requires the actual coefficients of $Z$. Matching does not equate two bare subtractions.

## 3. Transport of the gauge

The classical change of [PHYSICAL §§2–3](PHYSICAL.md#2-a-local-coordinate-change) has a differential at the free origin which includes the quadratic antifield translation. Transport the **physical** free covariance with this linear map. At nonzero physical momentum let $M$ be the transformed linear BV differential. The transported Landau graph gives a contraction $h_0$ with
$$
 Mh_0+h_0M=1,\qquad h_0^2=0 .
$$
Indeed in field and flattened-antifield coordinates its image is the gauge graph, which is Lagrangian. The map from that graph to the complementary block is the gauge Hessian. Its inverse extended by zero on the graph is $h_0$. The remaining block relations follow from $M^2=0$. Nondegeneracy is the physical statement of §1, including the nonminimal pair. These formulas concern the physical momentum, before applying the comparison of prescriptions.

For the other endpoint take the algebraic reversal on the removed pairs and on their duals. On the retained kinetic complex take the contraction $h_1$ on $-d'$ by the corresponding signed codifferential divided by $\bar p^2$. In coordinates the codifferential of $d'$ is
$$
 -\partial_t\iota_{\partial_t}-4\partial_z\iota_{\partial_{\bar z}}.
$$
The anticommutator on $d'$ is $-\partial_t^2-4\partial_z\partial_{\bar z}$. The linear term $\mathsf k\partial\mathbf c$ on $\mathbf B$ anticommutes with this contraction since it is odd on the internal coefficients and commutes with the derivatives. Hence $Mh_1+h_1M=1$, $h_1^2=0$ with the **nonzero** level still in $M$. The retained mixed line pairs just $\mathbf B,\mathbf c$ and $\boldsymbol\psi,\boldsymbol\phi$. This is also obtained by treating the level as a two-point vertex. Its two contracted lines contain two equal form directions and wedge to zero.

For $0\le s\le1$ put $h=(1-s)h_0+s h_1$. Use $h_s=hMh$. The endpoints are unchanged. The products $Mh,hM$ are complementary idempotents, so
$$
 Mh_s+h_sM=1,\qquad h_s^2=0 .
$$
The second identity uses $(Mh)(hM)=0$. Graded transpose with the BV pairing preserves the required symmetry because the product is palindromic. With $ds$ on the left, the total contraction is
$$
 h_s+ds\,h_s\partial_s h_s .
$$
Its square is zero, and it contracts $M+ds\,\partial_s$. For the last check use $[M,h_s\partial_s h_s]=\partial_s h_s$ and $h_s(\partial_s h_s)h_s=0$.

All symbols are rational polynomials over powers of $\bar p^2$. Their inverse Fourier kernels are smooth away from the origin. With the single charge turned on, use the weight $\Delta_{\rm can}+\mathrm{gh}/2$ for physical fields, including antifields. The minimum is $1/2$. Ordinary paired symbols have degree at least $-2$ and the $ds$ coefficient at least $-5/2$. The angular functions are smooth. Both degrees are integrable at zero in three dimensions. At infinity Taylor subtraction applies to the family as in §2. One may use the heat cutoff or extend the denominators to $p^2$ before the finite local comparison. The source proof with the extra exterior variable gives a local master field $D^s+ds\,A^s$ satisfying the square identity with $ds\,\partial_s$. On an interaction and its sources evolve by
$$
 \partial_s\mathcal V_s=-A^s(\mathcal V_s),\qquad
 \partial_s\mathcal O_s=-dA^s_{\mathcal V_s}(\mathcal O_s).
$$
These are the two coefficients of the family master equation, as in [Stage 45 §2](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection). In the full pairing calculation the form part of the tree contact is zero by the contraction identity. Thus the transport is the identity at tree order. The reverse path is its inverse.

Include the constant shift of [WARD](WARD.md). The rotation Hamiltonian $H_w$ is the BV pairing of a field with the rotation of the conjugate slot. Its two-line contraction vanishes since the image of $h_s$ is isotropic, contains the image of $h_s\partial_s h_s$ and is invariant under the rotation. Its supertrace is zero. Hence it is terminal in this family too, and the proof of the shifted equation in [Stage 43 §1](../stage43/SHIFT.md#1-the-curvature-of-the-shifted-equation) applies. Choose subtractions with the terminal identity by attaching the terminal line after subtraction. The shift is constant in field space and commutes with every field-independent Wick operator. The linear coordinate change uses the ghost only through derivatives.

## 4. The reduced prescription

On the retained slots continue just the scalar denominator of the physical $h_1$ to $p^2$ and keep the codifferential physical. With $Q$ now the physical **free** differential, including the level, the identity on such a paired line becomes
$$
 [\partial_{P_d},Q]-\Delta_d=-\frac{\hat p^2}{p^2}\Delta_d .
$$
This follows from the two anticommutators at the second endpoint of §3. On the removed pairs the algebraic contraction has no such remainder. A prescription defined by these lines suffices, since it compares to the physical continued blocks by §§2–3. [CUTS](CUTS.md) evaluates the right side as a dimensionally regulated insertion. In particular it is retained before the pole limit.

At the reduced endpoint the shifted equation on a removed pair $Qu=v$ includes $(R_wu)v^\ddagger$ and analogously for the other pairs. This gives $Qv=R_wu$ in the extension. There are no couplings to retained variables. Indeed the nonlinear field coordinates can be chosen as $v=Qu$ **including** the gauge action. Acting on them by the shifted differential gives $R_wu$ since $i_wu=0$. In the shifted equation the physical density is closed. Its restriction and the difference used in the antifield translation have the same property. The pair-count contraction in [PHYSICAL](PHYSICAL.md#3-the-two-surviving-field-densities) still works, since its graded commutator with the extra derivation $v\mapsto R_wu$ vanishes. These statements hold on the invariant algebra. They give exactly the compensator and the retained shifted equation. Single contractions in the decoupled rotation sector are terminal and multiple pair-only vacuum contractions cancel in the normalized exponential.

Undo the positive-field-order part of the canonical substitution with its local generator $\Psi_s$ by
$$
 \partial_s\mathcal V_s=dD_{{\rm loc},\mathcal V_s}(\Psi_s)+i_w\Psi_s .
$$
The derivative on sources transports the insertion, including the contact derivatives when several sources are present. The right side is the commutator of the shifted master field with translation by the invariant generator. It preserves solutions. At tree order it is the desired change of variables, including its constant shift derivative. Equations in §§2–4 give the inverse comparison as well.
