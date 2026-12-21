# Can the whole BMHV breaking be put in the master defect?

[Background cut](CUT.md) · [Paper I kinetic term](../papers/I_dr_axiomatic/sections/s09_general.tex#L26-L43) · [One-loop formula](COVARIANT.md#1-pair-cut-in-the-unshifted-physical-theory)

## 1. A strict lift on fields

Let $s_0$ be the four-dimensional classical BV derivation. Use independent barred jets, with $d=4-2\epsilon$, before any change to covariant tensor coordinates. A multiplicative lift commuting with the four physical derivatives has
$$
 \mathfrak E_\sharp(FG)=
 \mathfrak E_\sharp(F) G^\sharp+
 (-1)^{|F|}F^\sharp\mathfrak E_\sharp(G),\qquad
 \mathfrak E_\sharp(F)=\{S_0,F^\sharp\}_d-(s_0 F)^\sharp .
$$
Consequently the whole requirement is a condition on the lifted generators.

Choose the coefficients of the physical field antifields in the continued action to implement the lifted four-dimensional field variations. Keep the off-shell multiplets, with the auxiliary fields. Add the regulator kinetic and interaction terms without using the physical antifields in those additions. This gives $\mathfrak E_\sharp(F)=0$ on the full algebra of those field jets. Any extra field used in the continued inverse has its own BV pair. On the physical gauge-field slot use the barred derivative of the ghost. On a lifted Weyl field use its four-dimensional variation. Equivalently, starting with given continued transformations, subtract the antifield-linear functional of their differences on the physical components. The sign is chosen with the antifield at the right, so the coefficient of $\Phi^\ddagger_\Lambda$ is $\{S_0,\Phi^\Lambda\}_d$. These differences vanish on physical projection at tree level. Choose paired physical spinor tests and dual tests with identity evaluation, as in [the component conventions](../papers/I_dr_axiomatic/sections/s02_axioms.tex), before contracting the antifield coefficient. The unprojected continuations can still occur in the action and inverse. The replacement of a quadratic rigid-ghost coupling must also be made in the Gaussian or treated by insertions of the quadratic difference.

This is a choice of continuation. In particular keeping the literal $d$-dimensional variations of [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L37-L48) while imposing the new equality by hand is not that choice. Use [local comparison](../stage43/SOURCES.md#2-local-master-field-from-separated-tests) for the finite action, insertions and varied insertions if changing a prescribed scheme. The choice extends to any additional antifield whose conjugate field has no regulator variation of its Euler derivative. Test that condition individually.

For an action split as the barred classical lift plus an antifield-independent regulator term $\mathcal E$ on a canonical physical sector, the extra part of the classical master defect is
$$
 \{S_{\rm cl}^\sharp,\mathcal E\}_d+\tfrac12\{\mathcal E,\mathcal E\}_d
 =\{S_{\rm cl}^\sharp,\mathcal E\}_d .
$$
This leaves a bulk cut even on insertions with zero operator defect.

## 2. Why strictness on every BV insertion is stronger

For the free neutral scalar the continued kinetic term contains
$$
 \mathcal E=\int d^d x\,(\hat\partial_m\bar\phi)(\hat\partial^m\phi).
$$
The conventional lift of the field and its independent dual is by the same symbols. In the [Paper I bracket](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L72-L83)
$$
 \{\mathcal E,\bar\phi\}_d=0,\qquad
 \{\mathcal E,\bar\phi^\ddagger\}_d=
 -\frac{\delta\mathcal E}{\delta\bar\phi}=\hat\partial_m\hat\partial^m\phi .
$$
The last term supplies the extra momentum in the inverse. On a plane wave its coefficient is $-\hat q^2$. It cannot vanish as an identity in $d$-dimensional jets.

More generally a regulator term commuting with all fields and antifields of a canonical summand has zero variational derivative in every direction of that summand. Scaling those variables from zero to their given value expresses the change of the functional as the integral of these variational derivatives contracted with the variables. The change is zero modulo a divergence. The term cannot modify their quadratic inverse or couple them to a regulator sector. Also by Jacobi, if the strict identity holds on a complex stable under $s_0$ then
$$
 \{\Delta_0,F^\sharp\}_d=\{S_0,\{S_0,F^\sharp\}_d\}_d
             =(s_0^2 F)^\sharp=0 .
$$
Thus a noncentral bulk master defect and a strict chain lift of the entire canonical BV algebra are incompatible in the usual regularized description. Covariantized operators can contain antifields, including the completion of the curvature. One cannot infer strictness on them from the field computation.

## 3. A single sourced master defect for all operators

Keep the actual continued action. Put the source $J$ on the right with the parity of $F$ and use $S_J=S_0+F^\sharp J$. For a single insertion take only the linear term. Then
$$
 \boxed{\displaystyle
 \tfrac12\{S_J,S_J\}_d
   -\left(\tfrac12\{S_{\rm cl}+FJ,S_{\rm cl}+FJ\}\right)^\sharp
 =\Delta_0+\mathfrak E_\sharp(F)J
   \quad\text{through degree one in }J.}
$$
The quadratic physical equation is used here. A continued regulator $\mathcal E$ independent of physical antifields still contributes $\{\mathcal E,F^\sharp\}_d J$. At any loop order substitute the full continued action and operator counterterms **before** taking the source coefficient, and subtract the already restored lower variations as in [RESPONSE §4](RESPONSE.md#4-recursion-without-a-nonlocal-inverse). This packages all markings in one variation of the master functional. No independent choice of a cut subtraction is required.

A second organization is useful when only the Gaussian changes. At the level of uncontracted vertices lift the four-dimensional BV system fibre by fibre in the hatted coordinates. Use the barred free differential $M$ and the barred canonical contraction $\Delta$ on these slots. The bracket on this system commutes with the lift because only barred derivatives and canonical evaluations occur. Put the $d$-dimensional inverse $P_d$ in the Wick exponential, fully retaining the hatted tensor algebra. For the interaction $V$ including the source, the operator identity is
$$
 \begin{aligned}
 -\hbar M e^{\hbar\partial_{P_d}}e^{-V/\hbar}
 =e^{\hbar\partial_{P_d}}\Big[
 &(MV+\tfrac12\{V,V\}-\hbar\Delta V)e^{-V/\hbar}\\
 &+\hbar^2\big([\partial_{P_d},M]-\Delta\big)e^{-V/\hbar}\Big].
 \end{aligned}
$$
Here $\partial_{P_d}$ pairs two slots and $M$ is linear. There is no second commutator because the first commutator is a constant contraction. If the full continued theory uses extra slots, extend the free linear map to them, include their canonical contractions and include the difference of the actual and the fibrewise vertices in $V$. For instance one can use a symplectic complement of the lifted field and dual tests, and subtract and add back every vertex on that complement. The change in the Gaussian identity must use the same extension. The scalar expression $-\hat q^2\Delta/q^2$ for the last difference is valid on the [retained block](../stage42/eft/REDUCTION.md#1-classical-charges-and-the-regulator), not on arbitrary physical spinor slots. Evanescent interaction terms in $V$ contribute to the first line. In this organization the strict bracket is the bracket of the **barred vertices**, while the continued Gaussian has a defect that can also hit the source. Neither organization requires twisting the BMHV theory.
