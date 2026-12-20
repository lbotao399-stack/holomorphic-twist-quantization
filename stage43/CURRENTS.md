# Gauge and local R-current tests

[Paper I sign](../papers/I_dr_axiomatic/sections/s05_restoration.tex#L686-L705) · [Open matter cut](../papers/I_dr_axiomatic/sections/s09_general.tex#L214-L227) · [Abelian checks](../stage34/abelian/README.md) · [Script](tests/check_currents.py) · [Log](tests/currents.log)

## 1. The two gauge legs in BMHV

Use the [Paper I Clifford matrices](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L20-L26), $\varepsilon^{0123}=1$, and choose the current prescription preserving the gauge Ward identities. The scalar has $R$ charge $r_I$, its left fermion $r_I-1$, and the gaugino $+1$. Require the couplings to be invariant for a current symmetry. If a coupling transforms, the variation of the coupling multiplies its own insertion in the Ward identity.

First compute the parity-odd part with a vectorlike Dirac pair of opposite gauge representations in left-handed notation. For a unit axial charge both left fermions have charge one. Charge conjugation reverses the two gauge generators, preserving the symmetric trace. Thus one Weyl contribution is half the Dirac result. The same trace fixes the gauge-preserving assignment to a single chiral species in the anomaly-free gauge theory. This argument concerns the two-gauge-leg coefficient, and does not identify the separate consistent anomalies of a single anomalous chiral gauge theory with covariant ones.

For physical incoming gauge momenta $p,q$, set $k_0=\ell$, $k_1=\ell+p$, $k_2=\ell+p+q$. Barred slashes use the physical gamma matrices and hatted slashes their BMHV complement. In the orientation in which momentum increases along this list, divide the axial insertion by two for a Weyl fermion. Since the hat is the same on all three internal lines, the odd trace is
$$
\begin{aligned}
 &\operatorname{tr}\big(\hat{\not\ell}\gamma_5\not k_0
      \bar\gamma^\nu\not k_1\bar\gamma^\sigma\not k_2\big)\\
 &=\hat\ell^2\operatorname{tr}\gamma_5\big(
   \bar\gamma^\nu\bar{\not k}_1\bar\gamma^\sigma\bar{\not k}_2
   +\bar{\not k}_0\bar\gamma^\nu\bar\gamma^\sigma\bar{\not k}_2
   +\bar{\not k}_0\bar\gamma^\nu\bar{\not k}_1\bar\gamma^\sigma\big)\\
 &=-4\hat\ell^2\varepsilon^{\mu\nu\rho\sigma}
   (k_{1\mu}k_{2\rho}-k_{0\mu}k_{2\rho}+k_{0\mu}k_{1\rho})
 =-4\hat\ell^2\varepsilon^{\mu\nu\rho\sigma}p_\mu q_\rho .
\end{aligned}
$$
The two-bar trace of $\gamma_5$ vanishes. Each single internal hat crosses an even number of physical matrices. For positive Feynman denominator parameter $M^2$, $d=4-2\epsilon$, the shifted integral is
$$
 \int\frac{d^d\ell}{(2\pi)^d}\frac{\hat\ell^2}{(\ell^2+M^2)^3}
  =\frac{-\epsilon\,\Gamma(\epsilon)(M^2)^{-\epsilon}}{2(4\pi)^{2-\epsilon}}
 \ \xrightarrow{\epsilon\to0}\ -\frac1{32\pi^2}.
$$
Indeed the hatted Gaussian moment is $(d-4)/(2t)$ at Schwinger time $t$. The two-simplex has volume $1/2$, cancelling the denominator factor $2$. The closed loop sign and $i\hat\gamma^m\gamma_5\hat\partial_m$ give two minus signs. The inverse expansion has $(ig)^2(-i)^3=-ig^2$. Thus the coefficient of the ordered $\varepsilon^{\mu\nu\rho\sigma}p_\mu V_\nu q_\rho V_\sigma$ is $-i\hbar g^2/(8\pi^2)$ times the trace. The quadratic part of $\varepsilon ff$ gives $-4$ times that ordered tensor. The two functional derivatives symmetrize both the amplitude and the density. Gauge covariance completes the field strengths.

On the heat side the endomorphism of $\not\nabla^2$ is $-ig\gamma^\mu\gamma^\nu f_{\mu\nu}{}^At_A/2$. The only term surviving the chiral trace at dimension four is its square divided by two. The scalar connection curvature term has zero chiral trace. The coefficient is
$$
 \frac1{(4\pi)^2}\frac12\left(-\frac{g^2}{4}\right)(-4)
 =\frac{g^2}{32\pi^2}.
$$
This is the covariant heat trace for the Jacobian. The holomorphic field differential uses its own heat regulator.

For the test function $\vartheta_R$ in Paper I the local gauge-field term is therefore
$$
\boxed{\displaystyle
 \mathcal A_{\rm chiral}^{(1)}[\vartheta_R]
 =\frac{i\hbar g^2}{32\pi^2}\int d^4x\,
 \vartheta_R\,\varepsilon^{\mu\nu\rho\sigma} f_{\mu\nu}{}^A f_{\rho\sigma}{}^B
 \left(\operatorname{tr}_{\rm ad}t_A t_B+
 \operatorname{tr}_{\mathcal R}\big((r-1)t_A t_B\big)\right) .}
$$
Here $r$ is the operator with eigenvalue $r_I$ on each scalar multiplet, commuting with the gauge action. A finite divergence of the chosen current, such as the term in [Paper I](../papers/I_dr_axiomatic/sections/s05_restoration.tex#L700-L705), is separate. With the Adler–Bardeen current normalization and its hypotheses this is the protected anomaly coefficient. The calculation here verifies its one-loop value directly. The proof of [FULL](FULL.md) does not require that theorem for an arbitrary effective current.

For constant $\vartheta_R$ and compactly supported perturbations about the trivial bundle, the integral of the characteristic density vanishes by the transgression from the zero connection. Explicitly for the connection $tV$, the curvature variation is $\partial_t f(tV)=\nabla_{tV}V$ in exterior notation. Hence $\partial_t\operatorname{tr}(f(tV)\wedge f(tV))=2d\operatorname{tr}(V\wedge f(tV))$ by Bianchi. A varying $\vartheta_R$ leaves the derivative of the test. The primitive contains the connection itself and does not define a gauge-invariant current improvement. Thus a constant grading is compatible with a nonzero local mixed anomaly. On general bundles and with background gauge fields this distinction matters.

## 2. Independent tests on a reductive algebra

The **dynamical** flat-space gauge test is $\operatorname{tr}_{\mathcal R}(t_{(A}t_Bt_{C)})=0$. For a central generator $t_U$ and simple generators $t_B,t_C$, decompose the matter representation into multiplet summands $V_i$ with central charges $q_{U,i}$. The central conditions are
$$
 \sum_{\substack{i\\\mathrm{multiplet\ summands}}}
 \dim V_i\,q_{U,i}q_{V,i}q_{W,i}=0,\qquad
 \sum_{\substack{i\\\mathrm{multiplet\ summands}}}
 q_{U,i}\operatorname{tr}_{V_i}(t_Bt_C)=0 .
$$
Two central generators and one simple generator give zero by tracelessness. Include each simple-factor cubic. The gaugino is in the real adjoint, with zero cubic. The same symmetric trace is obtained from the [physical matter insertion](../papers/I_dr_axiomatic/sections/s09_general.tex#L214-L227). For any commuting flavour matrix $m$, the two transpose terms cancel between the supersymmetry and gauge cuts. The area $1/2$ and the two ghost substitutions $-2\bar\lambda$ yield
$$
 Q_1(\bar\phi_I m^I{}_J\widetilde\psi_+{}^J)
 =\frac{i\sqrt2g^2}{16\pi^2}\operatorname{tr}_{\mathcal R}(m t_A t_B)
       \bar\lambda_{\dot a}{}^A\bar\lambda^{\dot a B}
$$
in the matched cubic theory. For $m=t_U$ the tree potential variation vanishes by invariance. The one-loop term measures exactly the mixed gauge cubic. There is no higher fan on this pair. The local $R$ current also rotates the supercharge. Its full anomaly cannot be obtained by using only this matter formula.

With background fields, the additional trace coefficients of [Intriligator and Wecht §§2.1–2.2](https://arxiv.org/pdf/hep-th/0304128) include
$$
\begin{aligned}
 \operatorname{Tr}R&=\dim\mathfrak g+\operatorname{tr}_{\mathcal R}(r-1),&
 \operatorname{Tr}R^3&=\dim\mathfrak g+\operatorname{tr}_{\mathcal R}(r-1)^3,\\
 \operatorname{Tr}R^2t_U&=\operatorname{tr}_{\mathcal R}((r-1)^2t_U),&
 \operatorname{Tr}t_U&=\operatorname{tr}_{\mathcal R}(t_U).
\end{aligned}
$$
$\operatorname{Tr}$ counts left-handed Weyl states. The last number is the gauge-gravity trace and also multiplies the standard-gauge Fayet–Iliopoulos tadpole. Direct heat integration gives
$$
 \hbar g\,\operatorname{tr}_{\mathcal R}(t_U)
 \int_\varepsilon^L\frac{dt}{(4\pi t)^2}
 =\frac{\hbar g\,\operatorname{tr}_{\mathcal R}(t_U)}{16\pi^2}
           (\varepsilon^{-1}-L^{-1}) .
$$
Its massless DR counterpart is scaleless. This power divergence does not enter the flat-space cubic test.

| matter | gauge check | separate coefficient |
|---|---|---|
| pure simple Yang–Mills | zero | mixed $R$ tensor $C_2(\mathfrak g)\kappa_{AB}$ |
| three adjoints, $r=2/3$ | zero | mixed $R$ tensor zero, $\operatorname{Tr} R^3=8\dim\mathfrak g/9$ |
| $U(1)^2$, charges $\pm(1,2),\pm(1,-1)$, $r=2/3$ | zero | mixed $R$ matrix with rows $(-4/3,-2/3),(-2/3,-10/3)$ |
| eight charges $+1$ and one $-2$ | $8-8=0$ | linear trace $8-2=6$ |
| $(1,1),(1,-1),(-1,0),(-1,0)$ | cubic polynomial $6x_0x_1^2$ | both individual cubes vanish |

The two $x$ entries are the coefficients of a trial central generator. [The exact tests](tests/currents.log) compare the current descendants to every ordered central trace, including the anomalous control.
