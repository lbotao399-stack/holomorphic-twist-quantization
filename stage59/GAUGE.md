# Mixed gauge and matter inputs, with the finite action term

[Ordered amplitudes](matter.log) · [Bulk graphs](bulk.py) · [Bulk result](bulk.log) · [Physical source map](source_map.py)

Use the [cubic engine signs](README.md), a gauge-invariant $W,\bar W$, and the sterile continuation. Take the rigid coefficient, no external ghosts, antifields or gauge fields in the two-slot terms below. All input plus derivatives are arbitrary. Physical BRST classes require anomaly cancellation. This calculation singles out the pure-matter outputs carrying a holomorphic Yukawa coupling and one gauge coupling per curvature input. The $g^2$ gauge and $g\bar Y$ rows of Stage 52 and exterior gauge fields require their own terms.

## 1. Root variation and graphs

For the [curvature completion](../stage57/README.md#1-why-both-scalar-attachments-enter) the variation at zero ghosts and antifields reads
$$
 Q_0\mathfrak f_A=\sqrt2\,g\,\bar\phi_I(\rho_A)^I{}_J\psi_+^J .
$$
A variation of the connection in a plus derivative leaves a gaugino. The field-only output here contains none. The other physical rules are $Q_0\bar\phi_I=0$, $Q_0\psi_+^I=-i\sqrt2\partial^I\bar W$.

[curvature.py](curvature.py) expands the operator defect, the quadratic and cubic rigid breaking, and the gauge breaking with the mixing. At exterior matter valence three, with one curvature, each nonzero open path uses one gauge vertex and two cubic potential vertices, allowing the variation to replace a vertex. With two curvatures the path uses two gauge vertices and one potential vertex. In particular the separate gauge vertices in the latter case cannot be replaced by a seagull. Its two internal slots would be exhausted by the two gauge ends, disconnecting the potential vertex. A root connection term with two curvature inputs would leave a gauge field outside. With one curvature it would consume the only gauge coupling and leave no vertex that can take the gauge ends. A quartic variation at $g\bar Y$ on the barred slots cancels by invariance of $\bar W$. Its vector derivative terms combine into the derivative of the invariant scalar, and its $\lambda_-\bar\phi^3$ term is proportional to $\bar\phi_I(\rho_A)^I{}_J\partial^J\bar W=0$. The holomorphic potential has no nonlinear variation. A quartic breaking with two gauge ends at order $g^2$ would require a vector in a hatted slot to survive the four-dimensional variation. Both curvature ends at this order are barred vectors. The gauge-invariant barred sum is taken before the projection.

On the ordered domain $1>t_1>t_2>t_3>0$ use $x_j=\beta+t_j(\alpha-\beta)$. Put $z=\alpha-\beta$ and use $P,K$ and the exponential of [WZ §3](WZ.md#3-independent-finite-differences). Let $p_3$ be the momentum of the last factor in the indicated order. In the table the factor in the second column multiplies each of the last three columns. Suppress $1/(16\pi^2)$. The ordered products are written out below. The gauge label of a curvature contracts with its generator.

| Input at $\alpha,\beta$ | Common factor | Rigid breaking | Operator defect | Sum |
|---|---|---|---|---|
| $\bar\phi_I,\mathfrak f_A$ | $\sqrt2 g$ | $2+iz\cdot(K-P)$ | $-2-iz\cdot(K-P+p_3)$ | $-iz\cdot p_3$ |
| $\psi_+^I,\mathfrak f_A$ | $\sqrt2 g$ | $-2-iz\cdot(K-P)$ | $2+iz\cdot K$ | $iz\cdot P$ |
| $\mathfrak f_A,\mathfrak f_B$ | $\sqrt2 g^2$ | $0$ | $-z\cdot P$ | $-z\cdot P$ |

[matter.py](matter.py) verifies each sign on the two orientations **before** adding them. In order down the table the three tensors are
$$
\begin{aligned}
 &Y_{IKM}\psi_+^K(x_1)\,
 \partial^M\partial^L\bar W(x_2)\,
 \bar\phi_H(x_3)(\rho_A)^H{}_L,\\
 &\partial^I\partial^H\bar W(x_1)\,
 Y_{HKM}\psi_+^K(x_2)\,(\rho_A)^M{}_L\psi_+^L(x_3),\\
 &(\rho_A)^H{}_J\psi_+^J(x_1)\,
 Y_{HKM}\psi_+^K(x_2)\,(\rho_B)^M{}_L\psi_+^L(x_3).
\end{aligned}
$$
In the second and third rows take the odd outputs in the displayed order. Permuting labelled legs supplies their signature. [The recorded run](matter.log) checks both scalar assignments, both two-fermion assignments and all six three-fermion assignments. The four-field tests at $\bar\phi\psi_+^3$ and $\psi_+^4$ give zero eligible terms after 18,240 and 56,064 contractions respectively. At five fields for $\bar\phi,\mathfrak f$ only $\psi_+^5$ can have the required $R$ charge among the zero-weight matter fields. Its flavour degree requires a $\bar Y$ vertex, which cannot supply an exterior $\psi_+$. The bound $4n_F+2n_{\bar\phi}+n_{\psi_+}=5$ follows by multiplying the output $R$ charge by $-3$. It is four for $\psi_+,\mathfrak f$ and three for $\mathfrak f,\mathfrak f$.

## 2. The boundary of the ordered region

Extend the even map $T$ of [WZ §4](WZ.md#4-the-physical-operation) by
$$
 T(\bar\phi_I(\alpha)\mathfrak f_A(\beta))
 =ig\int_0^1dt_1\int_0^{t_1}dt_2\,
 Y_{IKM}\psi_+^K(x_1)(\rho_A)^M{}_L\psi_+^L(x_2).
$$
No other new pair contributes in this projection. On the scalar–curvature row the sum in §1 differentiates the exponential by $-\partial_{t_3}$. The two endpoints therefore give
$$
 \bar\phi_H(\beta)(\rho_A)^H{}_L-\bar\phi_H(x_2)(\rho_A)^H{}_L
$$
in place of the last factor. The second term uses the differentiated invariant identity
$$
 \bar\phi_H(\rho_A)^H{}_L\partial^M\partial^L\bar W
   =-(\rho_A)^M{}_L\partial^L\bar W .
$$
Add the [two-field auxiliary row](README.md#2-the-extra-rows) with $F^K=-\partial^K\bar W$. Stripping $\sqrt2 g$ and the triangle integral leaves
$$
 \begin{aligned}
 &Y_{IKM}\psi_+^K(x_1)\partial^M\partial^L\bar W(x_2)
          \bar\phi_H(\beta)(\rho_A)^H{}_L\\
 &\quad-Y_{IKM}\partial^K\bar W(x_1)(\rho_A)^M{}_L\psi_+^L(x_2)
       +Y_{IKM}\psi_+^K(x_1)(\rho_A)^M{}_L\partial^L\bar W(x_2).
 \end{aligned}
$$
The first line is $T$ selecting the two different sites of $Q_0(\bar\phi_I\mathfrak f_A)$. The second is $-Q_0T$ including the sign on the second odd field.

For the other two inputs, $iz\cdot P$ differentiates the exponential by $\partial_{t_1}+\partial_{t_2}+\partial_{t_3}$. The second row gives
$$
 \partial^I\partial^H\bar W(\alpha)\,Y_{HKM}\psi_+^K(x_1)
                  (\rho_A)^M{}_L\psi_+^L(x_2)
 -\partial^I\partial^H\bar W(x_1)\,Y_{HKM}\psi_+^K(x_2)
                  (\rho_A)^M{}_L\psi_+^L(\beta).
$$
These are the two cross-site selections in $TQ_0(\psi_+^I\mathfrak f_A)$, with the minus from the first odd input. The third gives
$$
 i(\rho_A)^H{}_J\psi_+^J(\alpha)Y_{HKM}\psi_+^K(x_1)
                        (\rho_B)^M{}_L\psi_+^L(x_2)
 -i(\rho_A)^H{}_J\psi_+^J(x_1)Y_{HKM}\psi_+^K(x_2)
                        (\rho_B)^M{}_L\psi_+^L(\beta).
$$
To get the first term from $TQ_0(\mathfrak f_A\mathfrak f_B)$ move the spectator $\rho_A\psi_+$ past two odd outputs. For the other term exchange two odd outputs once. At coincidence the raw three-fermion row vanishes. Discarding the total derivative of the exponential would lose every nonconstant input jet of that row.

## 3. The same-site selection is fixed by a bulk graph

Take the $\bar\phi_N,\lambda_-^A,F^K$ coefficient of the rigid action breaking at degree $gY\bar Y$ and zero momenta, with an infrared mass for the local residue. [bulk.py](bulk.py) uses the [Cartesian radial rule](../stage57/WARD.md#1-residues) and keeps both spinor chiralities before restriction. It finds one nonzero tensor after 144 contractions, zero summed pole and the finite term
$$
 \frac{ig}{16\pi^2}\bar\phi_N\lambda_-^A
       Y_{IKM}\bar Y^{JMN}(\rho_A)^I{}_J F^K .
$$
For the independent $F\bar F$ normalization take zero finite change, as in [the auxiliary equation](WZ.md#4-the-physical-operation). The $g$-linear nonlinear variation of $\bar F$ has no one-loop one-particle irreducible source graph at this degree. Its external $\lambda_-$ must come from that very vertex, leaving only one quantum slot. Fix the rigid linear variations. Since $Q_-(\lambda_-\psi_+)$ contains $-i\sqrt2\lambda_- F$, the required component of the action counterterm is
$$
 \frac{\sqrt2g}{2(16\pi^2)}\bar\phi_N\lambda_-^A
      Y_{IKM}\bar Y^{JMN}(\rho_A)^I{}_J\psi_+^K .
$$
Taking the left derivative in $\lambda_-^A$ with the engine's unit dual coefficient produces
$$
 \frac{\sqrt2g}{16\pi^2}\,
 T\big(\bar\phi_I(\rho_A)^I{}_J\psi_+^J\big).
$$
The $1/2$ in $T$ is the area of the triangle at the common site. This counterterm supplies precisely the same-site selections of $TQ_0$. The sign on a right-hand site includes the parity of the first letter. Together with §2 this yields
$$
 16\pi^2 Q_1\big|_{\text{specified }Y\text{ terms}}=TQ_0-Q_0T .
$$
This is an identity of the stated coefficients before the supersymmetry quotient. Gauge-covariant extensions of a finite change, or other coefficients of the bulk action, need their own Ward equations.

[source_map.py](source_map.py) uses the singlet plus the adjoint of $\mathfrak{su}(2)$, with the supplied Euclidean adjoint metric. The two endpoints and two interior points are independent labels in a graded polynomial algebra. The test applies the ordinary product rule for $Q_0$, all pair selections for $T$, and compares with the separate face and action rows. The [three sets of 81 tests](source_map.log) include the additional fourth derivative of $W$ in [WZ §2](WZ.md#2-all-ways-through-the-matter-vertices). Removing the bulk action term breaks 33 identities per set. The two higher-degree tests exercise the polarized algebra only.
