# Stage 57. The missing varied-source subtraction at order $g^3$

[Ward calculation](WARD.md) · [Primitive cycle](cycle.py) · [All 23 finite sequences and pole terms](graphs.json) · [Open tensor check](restore.log) · [Mixed bases](mixed.log)

This resolves the [mixed-basis remainder of Stage 36](../stage36/ch3_1_4/README.md#4-closing-discrepancy-4-the-finite-symmetry-restoring-counterterm-at-order-g³) in the $\bar\phi\,\bar\lambda\,V$ channel, with the order-$g^2$ composite basis held fixed. It extends the basis range of [Paper I, eqs. fullg and U](../papers/I_dr_axiomatic/sections/s09_general.tex#L470-L503). Work about the massless vacuum, in the single chiral Majorana continuations A and H, with vanishing external ghosts and antifields. For the physical Ward identity require bulk anomaly cancellation.

## 1. Why both scalar attachments enter

Use the invariant tensor $\eta^{IB}$ of Paper I in $\mathcal O=\eta^{IB}\bar\phi_I\hat{\mathfrak f}_B$. In the [Stage 25 engine](../stage25/model.py#L90-L118) the curvature has a $\lambda_-^\ddagger$ term with $K_S=1$. Its matter equation of motion is obtained by the left derivative of the [first Yukawa vertex](../stage26/chiral/cmodel.py#L118-L122). Since the entry $-\varepsilon^{21}$ is $1$, at zero ghosts and antifields the classical variation is
$$
 s_0\mathcal O=\sqrt2\,g\,\eta^{IB}\bar\phi_I\bar\phi_J
                       (\rho_B)^J{}_K\psi_+^K .
$$
Here $\rho_B$ is the generator in $\nabla=\partial+gV^B\rho_B$. This expression vanishes for a lone adjoint with its invariant metric. In a direct sum the generator also acts on the other summands. Gauge invariance alone does not make $\mathcal O$ a cycle.

The [linear source equation](../stage43/SOURCES.md#4-all-orders-and-the-remainder-at-finite-scale) contains at one loop
$$
 \{S_1,\mathcal O\}+s_0\delta_1\mathcal O-\delta_1(s_0\mathcal O).
$$
The finite term on the rightmost input is fixed by its **own** BRST defect. Use the reference transpose in the single-Majorana hat kinetic term. Read the following arrays as the outputs on $\bar\phi_C,\bar\lambda^D,V^E$, suppressing the common $\eta^{AB}$, $g^3/(16\pi^2)$ and spin matrix $(C_4\gamma^\mu)_{-\dot\alpha}$. The capital names label the [slots in the graph file](graphs.json). The variable $\rho_E$ always belongs to the external vector.

| Contribution | Coefficient in these slots |
|---|---|
| Four ring orders containing the transposed generator | $(\rho_B\rho_E^T\rho_D)^C{}_A$ |
| Restoring bulk bracket through $\lambda_-^\ddagger$ | $+\delta^C_A\operatorname{tr}_{\mathcal R}\big(\rho_B(\rho_E^T+\rho_E)\rho_D\big)$ |
| $-\delta_1(s_0\mathcal O)$, external $\bar\phi_I$ | $-\delta^C_A\operatorname{tr}_{\mathcal R}\big(\rho_B(\rho_E^T+\rho_E)\rho_D\big)$ |
| $-\delta_1(s_0\mathcal O)$, external $\bar\phi_J$ | $-\big(\rho_B(\rho_E^T+\rho_E)\rho_D\big)^C{}_A$ |

Their sum is $-(\rho_B\rho_E\rho_D)^C{}_A$. This is the real-frame substitution $\rho_E^T\mapsto-\rho_E$ derived without imposing orthogonality. The [two gauge-defect calculations](WARD.md) give the two counterterms independently. Neither projection onto irreducible blocks nor a split of the one-site equation of motion enters. In particular the prescription is linear in the symmetric coefficient of the two scalar slots of $s_0\mathcal O$.

## 2. Open colour result

Use $F^X{}_{BD}$ for the structure constants, lowering with the supplied invariant gauge metric. Write $C_{BD}=F_{BXY}F_D{}^{XY}$. In [restore.log](restore.log) a word `BED` means the matrix product $\rho_B\rho_E\rho_D$ in exactly that order. A scalar gauge tensor in this table multiplies the identity on matter. The common spin and loop units are those above with one fewer $g$ at degree two.

| External factor | Coefficient of the ring sum with the preceding restoration |
|---|---|
| $i p_{\bar\phi,\mu}$ | $2\rho_B\rho_D-\rho_D\rho_B$ |
| $i p_{\bar\lambda,\mu}$ | $[\rho_B,\rho_D]/2-C_{BD}\mathbf1$ |
| $V^E_\mu$ | $-\rho_B\rho_D\rho_E+\rho_B\rho_E\rho_D/2+\rho_D\rho_B\rho_E/2+\rho_D\rho_E\rho_B/2-3\rho_E\rho_B\rho_D/2+5C_{BX}F^X{}_{DE}\mathbf1/4$ |

The calculation uses 392 ordered contractions at degree two and 8,140 at degree three. The external-ghost test has no admissible contraction in 2,510 sequences. The only colour-loop simplification beyond the commutator uses
$$
 F_{BXY}F_D{}^X{}_Z F_E{}^{YZ}=\tfrac12 C_{BX}F^X{}_{DE}.
$$
Indeed the left side in an orthonormal frame is $-\operatorname{tr}_{\rm ad}(\rho_B\rho_D\rho_E)$. Reversing by transpose gives $\operatorname{tr}_{\rm ad}(\rho_B\rho_E\rho_D)$, with $\operatorname{tr}_{\rm ad}(\rho_B\rho_X)=-C_{BX}$.


## 3. Contract with the invariant tensor

Let $\eta^B$ denote the matter vector with components $\eta^{IB}$. Equivariance means $\rho_D\eta^B=-F^B{}_{DX}\eta^X$. In particular
$$
 \rho_B\eta^B=0,\qquad
 \rho_B\rho_D\eta^B=-F^B{}_{DX}\rho_B\eta^X=C_{DX}\eta^X,\qquad
 \rho_E C_{DX}\eta^X=-C_{BX}F^X{}_{DE}\eta^B.
$$
Applying equivariance three times and using the trace identity gives
$$
 \rho_B\rho_E\rho_D\eta^B
 =-\tfrac12 C_{BX}F^X{}_{DE}\eta^B
 =\tfrac12\rho_E C_{DX}\eta^X .
$$
Exchange $D,E$ for the opposite order. The three-field row of the table consequently has coefficient
$$
 \left(\tfrac12+\tfrac14-\tfrac12+0-\tfrac32-\tfrac54\right)
 \rho_E C_{DX}\eta^X=-\tfrac52\rho_E C_{DX}\eta^X.
$$
The two-field derivative coefficients are $2 C_{DX}\eta^X$ and $-C_{DX}\eta^X/2$. Covariantizing a lower matter slot and an upper gaugino slot gives exactly
$$
 -2\rho_E C_{DX}\eta^X-\tfrac12 F^X{}_{ED}C_{BX}\eta^B
 =-\tfrac52\rho_E C_{DX}\eta^X .
$$
The relative completion is $1+1/4=5/4$. The [independent adjoint evaluation](controls.log) gives $13/12+1/6=5/4$ from the two types of insertion. In the massless theory a local term with this scalar and gaugino has one remaining unit of dimension. At one loop, additional gauge powers in this channel require additional external vectors by the cycle count, so the two displayed degrees exhaust it. Field redefinitions or changes of the lower derivative normalization must also be transported through both source terms.

## 4. A component outside the old derivation patterns

[mixed.py](mixed.py) uses the traceless $3\times3$ matrix basis $E_{ij}+E_{ji},i(E_{ji}-E_{ij})$ for each of the ordered labels $(1,2),(1,3),(2,3)$, then the two diagonals $(1,-1,0)$ and $(1,1,-2)$. Here $E_{ij}$ is a matrix unit and the $i$ multiplying the difference denotes the imaginary unit. Its trace metric is $\operatorname{diag}(2,2,2,2,2,2,2,6)$. Adjoin the fundamental and dual matrices $t_j,-t_j^T$. On the total matter space the Hermitian metric has this adjoint block and the identity on the other two. The symmetric reference pairing has the same matrix in this frame.

For each triple $(j,k,l)=(1,3,9),(2,5,13)$ put $v=(e_j+e_k)/2+e_l$ in the total matter basis. Its squared norm is $2$. Apply the unitary map $u\mapsto u+(i-1)v\langle v,u\rangle/2$ successively, leaving the reference pairing fixed. Pull the resulting amplitudes back to the original frame. The trace of the symmetrized cubic vanishes in $\mathbf8\oplus\mathbf3\oplus\bar{\mathbf3}$. With only rings and bulk restoration, 60 of 64 gauge pairs have a nonzero remainder. At $D=E=1$ its component in row 12 is $-i$. A redefinition through $[V,\bar\lambda]$ vanishes on equal generators. Rotating the gaugino before the bracket still has image in the adjoint summand. Neither changes this component. Subtraction of the varied source gives zero for every pair, before taking any equation-of-motion quotient.

The anomalous $\mathbf8\oplus\mathbf3$ is only a channel check. The same subtraction removes a residue $3$ at $D=E=2$ in row 10 there. Its cubic gauge anomaly remains.

Run `python3 stage57/check.py`. The [physical calculation](restore.py) starts from vertices. The archived decimal weights enter only at the end of [controls.py](controls.py), after the exact per-order and total checks.
