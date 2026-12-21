# One physical derivative on the scalar–spinor invariant

[Open tensors](COLOUR.md) · [Implementation](covariant.py) · [Tests](check.py)

Take zero potentials and the invariant $\Psi^I\gamma_I$ with $\Psi$ first. Here $\gamma_I$ on input stands for $\bar\phi_I$. Consider the standard-gauge cut on
$$
 (\nabla_{+\dot\alpha}\Psi)^I\gamma_I
 =(\partial_{+\dot\alpha}\Psi)^I\gamma_I
  +g V^A_{+\dot\alpha}(\rho_A)^I{}_J\Psi^J\gamma_I .
$$
The first term gives exactly the split answer in [the determinant integral](README.md#1-from-the-physical-cut-to-the-holomorphic-integral). The only extra contribution uses one active $V_+$, since its projection is zero.

## 1. Ordered line calculation

Let $p,k$ be the plus symbols on the first and second outputs and write $L=\log(3/2)$ in this computation. In the first row below use $q$ for the incoming vector plus symbol. In each entry all displayed components are in the selected dotted direction. Use [the integral](PERIOD.md#2-one-integral-for-each-marked-position) on the three placements separately.

| Input | Output | `KPP` | `PKP` | `PPK` | Integrated coefficient |
|---|---|---:|---:|---:|---:|
| `V f` | `cf` | $2(q-p-k)$ | $-2(q-p-k)$ | $-2p$ | $(L-1/2)p$ |
| `V f` | `fc` | $0$ | $-2(q-p-k)$ | $2(q-p)$ | $(1/2-L)k$ |
| `V g` | `cg` | $-2k$ | $2(p+k)$ | $-2p$ | $0$ |
| `V g` | `gc` | $0$ | $-2(p+k)$ | $2p$ | $2L k$ |

Indeed each scalar integral on $1$ gives $-L$. The difference $\mathcal I_0^{(2)}(q)-\mathcal I_1^{(2)}(q)$ is $-(1/4+L/2)p$, by the radial expression. These two identities and their line permutations yield the table.

## 2. Contract after differentiating

Keep the order $\mathfrak c^C,\Psi,\gamma$ in the output. Put the two quadratic and cubic matrix products
$$
 K=\kappa^{AB}\rho_A\rho_B,\qquad B_C=\kappa^{AB}\rho_A\rho_C\rho_B .
$$
Here $K$ is the representation quadratic operator, with the sign of the anti-Hermitian action. It commutes with the representation. For `cf` use $\kappa^{BD} f_{A D C}\rho_B=[\rho_C,\rho_A]$ and the vector, dual, spinor orientation. For `fc` interchange the two odd output fields. For `gc` keep the order of the two generators on the dual. Multiplying the three nonzero rows in order gives
$$
 \begin{aligned}
 &(1/2-L)(B_C-K\rho_C),\\
 &(1/2-L)B_C,\\
 &-2L B_C .
 \end{aligned}
$$
Thus in these heat coordinates the standard minus split contact on the covariant insertion is
$$
 \boxed{\displaystyle
 \frac{g^3}{16\pi^2}
 (\partial_{+\dot\alpha}\mathfrak c^C)
 \gamma_I\big[(1-4L) B_C-(1/2-L)K\rho_C\big]^I{}_J\Psi^J .}
$$
The $C$ index is contracted against the differentiated ghost. The identity $\kappa^{AB}[\rho_A,[\rho_B,\rho_C]]=2(K\rho_C-B_C)$ also writes the second independent colour structure in terms of the adjoint Casimir. The result applies without requiring either Casimir to be scalar.

On a unit charge with $\rho=-i$ the matrix in brackets is $i(1/2-3L)$. The example in [the interface](README.md#2-execute-on-an-invariant-tensor) includes the opposite charge as well. Moving the derivative to the scalar reverses the connection term since the action is dual. Their sum is exactly the derivative of the undifferentiated result, also checked on the nonabelian examples. This is a representative-dependent contact of the physical gauge, before finite source matching and before the gauge-class projection for $Q_1$.
