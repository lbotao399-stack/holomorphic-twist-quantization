# One-loop action with constant superconformal ghosts

[Conventions](../n4/definitions.md) · [Continued vertices](../n4/theory/bv_dr/bv_dr.tex) · [Algebra](ALGEBRA.md) · [Separated insertions](RADIAL.md) · [Exact checks](clifford.py)

**Claim.** In the flat interacting $\mathfrak{su}(N)$ theory, $N\ge2$, with six adjoint scalars and four adjoint Weyl fermions, the equivariant master equation has a solution through order $\hbar$ for constant $\mathfrak{psl}(4|4)$ ghosts. Use moments of local vertices, perturbation theory around the trivial vacuum and no background connection for internal rotations. This file treats the action up to one rigid ghost. [ALGEBRA](ALGEBRA.md) treats the special spinor and the higher arities.

## 1. UV prescription

Use the minimal $S$ of [the four-dimensional data](../n4/theory/bv_dr/bv_dr.tex#L41-L60), with common inverse coupling in the pairing. Write $s$ for $\{S,-\}$ without the rigid ghosts here. Its integrated cohomology is modulo ordinary total derivatives. The nonminimal pair contracts and the gauge shift is canonical. The equation in [the N=4 convention](../n4/definitions.md#2-quantisation-and-quantum-differential) is $s_{\rm ext}F_1=\mathrm{Ob}$, where $s_{\rm ext}$ includes the rigid cochains and Chevalley–Eilenberg differential. The one-loop defect $\mathrm{Ob}$ has total degree one. Its locality and consistency follow by [the source argument](../stage43/SOURCES.md#2-local-master-field-from-separated-tests), using compact tests before taking moments. Equivalently amputate the trees. The first nonzero defect of the one-particle irreducible functional is local because the only graphs dressing the one-loop defect on the right are trees.

Use [Barnich, Brandt and Henneaux, §§6, 12.1 and 12.2](https://arxiv.org/pdf/hep-th/0002245). The regularity condition follows from time-derivative elimination for Yang–Mills and first-order fermions in [Stage 43](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost). There are no free Abelian gauge fields. A closed integrated degree-zero vertex is detected on physical fields modulo field equations and total derivatives. At fixed translation-invariant tensor parameters one also tests constant forms times a Chern–Simons density.

For short ultraviolet chains use Scheme D of [the DR calculation](../n4/theory/bv_dr/bv_dr.tex) and the insertion rule of [Stöckinger, §§3–4](https://arxiv.org/pdf/hep-ph/0503129). The full vector metric has trace $10$, the momentum projector has trace $D$, the chiral spin trace of the identity is $16$. Keep the formal Clifford algebra through subtraction. Gauge transformations are derivations in this continuation. Transposing an adjoint generator in an orthonormal frame gives its negative, hence the symmetrized cubic gauge trace is zero. Translations, rotations and constant internal rotations are linear changes with unit Jacobian. Keep these identities and the simultaneous reflection of one space and one internal axis.

For the zero-ghost action the divergent physical amplitudes have at most four external bosons, hence closed spin traces of length at most eight. The linear spinor trace bound is again eight below. There is no missing ten-index chiral trace in these UV coefficients. Use the actual four-dimensional chiral blocks on convergent remainders. To implement this prescription, extend divergent graphs with these external legs by the indicated subtractions at nonexceptional momenta and use the ordinary physical extensions on convergent graphs. A primitive one-loop graph has no proper loop subtractions on its cycle. Tree attachments are fixed separately. For the Ward coefficients tested below the trace bounds include the lower action vertices and their variations, so one can perform the indicated change of variables before subtraction. At higher field number a new primitive defect has negative permitted degree. No use of an anticommuting chirality trace for long finite chains is required.

## 2. The rigid Poincaré spinor

For a constant spinor $\xi$ the variation of the kinetic terms cancels by integration by parts and Bianchi. The remaining insertion is
$$
 \mathfrak F(\xi)=-\tfrac12\int d^D x\,
          (\lambda,\rho([\Gamma(\xi,\lambda),\lambda])) .
$$
Here $\rho$ is Clifford multiplication and $\Gamma$ is the spin bilinear of the action. In a physical orthonormal colour frame the antisymmetric structure tensor and the odd fields make the spin tensor symmetric in the three $\lambda$ slots. Up to the common coefficient this tensor is
$$
 T_{\alpha\beta\gamma\delta}=
 \rho^M_{\alpha\beta}\rho_{M\gamma\delta}
 +\rho^M_{\alpha\gamma}\rho_{M\delta\beta}
 +\rho^M_{\alpha\delta}\rho_{M\beta\gamma}.
$$
The four indices are chiral spin components and $M$ is contracted with the full vector metric. $T$ vanishes on the physical representation. Retain it in the continued algebra.

Exactly two lines at the insertion are internal in a one-loop irreducible graph. One fermion is already external. Weight $9/2$ leaves two cases.

**One external fermion.** With $j$ external bosons, $0\le j\le3$, the string $B$ joining the two internal spinors has at most $2j+1$ Clifford matrices. The symmetric part under transpose has ranks $1,5$ only, since reversing an antisymmetric product of rank $r$ gives $(-1)^{r(r-1)/2}$. The three contractions give
$$
  \rho^M\operatorname{tr}(\rho_M B)+\rho^M(B+B^{\mathsf T})\rho_M .
$$
For antisymmetric rank $r$ the sandwich multiplier is $(-1)^r(10-2r)$ by anticommuting the last matrix through the $r$ factors. Rank one gives $16+2(2-10)=0$. Rank five gives $2(10-10)=0$. Ranks three and seven are antisymmetric and have zero trace against rank one. This vanishes before momentum integration. Rank nine would require at least four external bosons.

**Three external fermions.** The cycle has two fermion propagators and a gauge or scalar propagator between the two ordinary cubic vertices. Only its logarithm can contribute. The two loop momenta contract with the momentum metric divided by $D$. The ordinary vertices sum over all ten components. The common colour tensor follows by antisymmetrizing the two adjoint matrices on the internal pair, using $[{\rm ad}_X,{\rm ad}_Y]={\rm ad}_{[X,Y]}$. All three choices of external leg at $T$ have the same sign after colour and odd statistics. For paired momentum and vector directions let $J$ be the antisymmetric part of the Clifford product on one external slot. The propagator followed by a vertex is the metric plus $J$. The mixed term vanishes by antisymmetry. Invariance of $T$ gives
$$
 (J_1+J_2+J_3)T=-J_\xi T,\qquad
 2\sum_{\substack{1\le i<j\le3\\\mathrm{fermion\ pairs}}}J_iJ_jT
 =\left(J_\xi^2-\sum_{\substack{1\le i\le3\\\mathrm{fermion\ slots}}}J_i^2\right)T .
$$
For orthogonal unit directions $J^2=-1$ and for equal directions $J=0$. Equivalently the full contraction of $J^2$ is $-D(10-1)$. The metric pieces give $3D\,T$ and the spin pieces $9D\,T$ before the common $1/D$ and orientation sign. Subtract the evanescent pole before projecting. There is no $(D-4)$ times a physical tensor.

For the terms without external BV variables the variation of the Laurent pole subtraction contributes poles only. Work with open tensor indices. In the tree bracket at one rigid spinor the joined index is a vector, scalar or spinor contraction. There is no closed trace of a momentum projector. The possible one-antifield vertices implement a field change or $A^*\lambda$, $\lambda^*\partial A$ and $\lambda^*[A,A]$ transformations, with the appropriate spin matrices. Derivatives always carry external momenta. The contracted Clifford labels in the variation are either full vector labels or lie on external fields. Equivalently use open pole tensors for the independent external components before splitting gauge fields and reduced scalars. Thus these brackets subtract poles including null tensors. With external ghosts and antifields zero the finite breaking vanishes. Its extension is a gauge cocycle by consistency, so §1 gives an exact breaking.


## 3. Scale

A primitive homogeneous logarithmic integral has a radial factor $\int_0^1 t^{(4-D)/2-1}dt=2/(4-D)$. Changing length scale differentiates its logarithm. Terms from rescaling field arguments are the field-counting boundaries. Pure power subtractions vanish in massless dimensional subtraction. Thus the scale obstruction is represented by the pole at zero ghosts times the scale variation of the regulator. It suffices to prove the pole exact.

Use the background gauge with unit gauge parameter. Differentiation in the gauge fermion changes the on-shell action by a gauge boundary. In fact put its parameter and the differential of the parameter in a contractible pair and read the coefficient of the latter in the gauge master identity. On a bosonic background the three determinants have a common covariant Laplacian including the reduced scalar potential. The Hessian of the curvature square with the gauge term cancels the longitudinal double derivative, and commuting the two covariant derivatives in the Dirac square gives the following additions to the common operator.

| field | factor in $\operatorname{Tr}\log$ | spin dimension | extra endomorphism |
|---|---:|---:|---|
| gauge and scalars | $1/2$ | $10$ | $-2\operatorname{ad}(F^M{}_N)$ |
| ghost pair | $-1$ | $1$ | $0$ |
| chiral fermion after squaring | $-1/4$ | $16$ | $-\tfrac12\rho^{MN}\operatorname{ad}(F_{MN})$ |

Here $\rho^{MN}=\tfrac12[\rho^M,\rho^N]$ on the chiral block. The scalar trace coefficient is $5-1-4=0$. The linear traces vanish. The quadratic traces in units of $\operatorname{ad}(F_{MN})\operatorname{ad}(F^{MN})$ are $-4$ and $-8$, giving $-4/2+8/4=0$. Higher powers have no pole since each endomorphism has weight two. This calculation includes the scalar potential at arbitrary noncommuting scalar background.

At two background fermions the only extra term of the one-loop determinant contracts two mixed Hessians with one boson and one fermion line. A coefficient linear in a scalar background $A_I$ can be computed at zero external scalar momentum with an auxiliary infrared cutoff. At linear order neither the boson Laplacian nor its spin term contains a constant $A_I$. The fermion inverse has numerator $\rho(ik+\operatorname{ad}A)$ and its squared denominator has no term linear in that constant scalar. Compare the momentum and scalar insertions into the logarithm. The Clifford multiplier is $2-10$ in both. For the momentum numerator the bubble identity follows by $k\mapsto p-k$,
$$
 \int\frac{k_\mu\,d^D k}{k^2(p-k)^2}
 =\frac{p_\mu}{2}\int\frac{d^D k}{k^2(p-k)^2}.
$$
For the scalar insertion use the adjoint matrices $T$ with quadratic Casimir $C_A$. Expanding the double commutator gives
$$
 T^J T_I T_J=C_A T_I-\tfrac12[T^J,[T_J,T_I]]
             =\tfrac12 C_A T_I .
$$
Here $J$ is a Lie algebra index and $T_I$ denotes the adjoint action of the chosen background $A_I$, with the same common factor of $i$ on both sides if using anti-Hermitian matrices. Thus the two coefficients are equal, $C_A/2$ before the common Clifford and loop factors. Background gauge covariance supplies the ordinary connection. The remaining physical pole is a multiple of $(\lambda,\not d_A\lambda)$, including its Yukawa term with the same coefficient. This is the field rescaling of $\lambda$ in $S$ and hence an integrated boundary with its antifield completion. Four external fermions exceed weight four. This proves the scale claim without assuming finiteness of elementary field propagators.

## 4. The special conformal vector

Keep $P,M,R$ linear in the minimal frame, where $P$ denotes translation, $M$ spacetime rotation and $R$ internal rotation. Their Hamiltonians have a single field with an external antifield. Such a vertex does not correct a one-particle irreducible cycle. In the nonminimal frame include the action on the nonminimal pair. Their Ward identities with any one moment are exact by translating or rotating the test. In particular the moment of the dilation subtraction can be used in the special conformal subtraction. In the convention $\Delta=2x\cdot\partial$ and $K_b=x^2 b\cdot\partial-2(b,x)x\cdot\partial$ its scalar coefficient is $-(b,x)$. Differentiate in the position to check the translation identity, including the rotation in $[P,K]$. Remaining antifield terms follow by the same moment of the field redefinition. Derivatives on the moment leave intrinsic terms.

More explicitly, after cancelling the scale breaking, form the remaining integrated special conformal breaking. Its translation derivative is zero by the consistency equation with $P$ because the two-generator component with $P$ is identically zero. A translation-invariant integrated moment admits a constant-coefficient representative. In the polarized momentum polynomial eliminate the last momentum for the total one and put the total derivatives on the momentum delta. A nonconstant highest derivative of the delta cannot be killed by multiplication by every component of the total momentum. At weight three only a translation-invariant vector in the internal singlet remains. The physical list is
$$
 \partial_\mu\operatorname{tr}(A_I A^I),\qquad
 \operatorname{tr}(\bar\lambda_i\bar\sigma_\mu\lambda^i),
 \qquad (*{\rm CS}_3)_\mu .
$$
The final entry uses the three-dimensional Chern–Simons form of the connection with exterior derivative $\operatorname{tr}(F\wedge F)$. There is no singlet with one curvature and one scalar, no scalar cubic with a vector slot and no traced single derivative of the curvature for a simple algebra. The first entry integrates to zero. The last two are axial under the simultaneous reflection. For the fermion, the full ten-dimensional vector bilinear of identical odd spinors is zero by symmetry of $\rho_\mu$. The nonzero singlet uses the difference of chiral projectors, changing sign under exchange of chiralities. Both axial coefficients vanish. This exhausts the integrated degree-zero obstruction. A constant-coefficient primitive leaves the translation relation unchanged.

All linear subtractions can be averaged over the compact rotations and the reflection real structure of [the N=4 definitions](../n4/definitions.md#4-conjugations). At order $\hbar$ the counterterm equation is linear. Finite changes of scheme in later steps must transform the adjoint operation and the operators together.
