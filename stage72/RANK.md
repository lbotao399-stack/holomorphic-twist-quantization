# Why two projected distances were wrong

Use the [$V_3$ redefinition space](../stage38/deriv_g3/ghost/ghost_min.py) comprising $X_1 E$, $X_2 E_{\rm lin}$, covariant variations, $Y_3$ and both types of $Z$. Let $U$ have orthonormal columns spanning its image in the joint coefficient matrix. With target $y$ and extra columns $G$, the distance is
$$
 \min_x\left\|(1-UU^\dagger)y-(1-UU^\dagger)Gx\right\|.
$$
The former least-squares cutoff was relative to the largest singular value **after** projection. For $L3,L5$ the projected block vanishes algebraically. Its numerical singular values consist of roundoff, and rescaling by their maximum can create spurious directions. The corrected [solver](../stage38/deriv_g3/ghost/ghost_min.py) uses $10^{-9}$ times the largest singular value of the original image matrix. It rejects singular values within a factor of ten of this cutoff and checks the rank increment independently on the augmented matrix. At zero rank the distance is exactly $\|(1-UU^\dagger)y\|$.

| Archived word | Former $L3$ | Former $L5$ | Corrected value for both |
|---|---:|---:|---:|
| [A](../stage38/deriv_g3/ghost/out/min_A0.json) | 4.382510815621474 | 3.9904640488678425 | 4.417824625306686 |
| [B](../stage38/deriv_g3/ghost/out/min_B0.json) | 4.486796101229491 | 4.334346624582781 | 4.511124477327769 |

Only these four fields changed in the archived numerical outputs. Each was set to the obstruction norm of its original run. The corrected runs preserve the sole one-type solution $L8$ with rank six in the quotient.

## Algebraic calculation

Use the [Stage 38 ordering](../stage38/deriv_g3/basis38.py#L179-L194) and the [chain $T$](README.md#2-an-exact-obstruction-test). At this field degree $f=\partial_{\dot a}V^{\dot a}$. Thus
$$
 L5=V_{\dot b} E_{\rm lin} f,\qquad
 L3=f\bar\lambda_{\dot b}f .
$$
The first belongs to $X_2 E_{\rm lin}$. For the second the two equal curvature slots leave
$$
 S_1=T(\bar\lambda_{\dot b},f,f),\qquad
 S_2=T(f,\bar\lambda_{\dot b},f),\qquad
 S_3=T(f,f,\bar\lambda_{\dot b}).
$$
The Jacobi identity and invariance of the trace give
$$
\begin{aligned}
 c_4([\bar\lambda_{\dot b},f],f)
 &=\langle[[A,\bar\lambda_{\dot b}],f]+[\bar\lambda_{\dot b},[A,f]],[B,f]\rangle
 =S_3-S_1,\\
 c_4(f,[\bar\lambda_{\dot b},f])&=S_2-S_3.
\end{aligned}
$$
Both are covariant variations modulo $E$. For $Z$ take $f\bar\lambda_{\dot b}$ with colour `FF_ud_Xe`. The two rotations give $S_3,-S_3$. Hence `pairs_Z` gives $-2S_3$ on $A$ and $2S_3$ on $B$. The other channels are zero. This puts all three chains in the image.

Finally the two-component alternating tensor gives
$$
 L2-L1=L3,\qquad L4-L6=L5,\qquad L9-L7=L8 .
$$
[identities.py](identities.py) checks these identities on all six chains and both dotted components in the free associative algebra. [The separate two-row test](README.md#2-an-exact-obstruction-test) detects $L8$ directly.
