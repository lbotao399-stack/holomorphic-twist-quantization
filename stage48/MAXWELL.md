# Compact four-dimensional gauge flux and the auxiliary contour

[Scalar comparison](KAHLER.md) · [Flux and sign tests](maxwell.py)

## 1. The affine Dolbeault differential

Use the compact Abelian vector of [CDFK (2.10), (2.13)–(2.16), (2.29)–(2.32)](https://arxiv.org/pdf/1407.2598#page=14) on a connected compact spin Kähler surface $M$. The quadratic form is the one in (2.10) on the unit Abelian generator. As usual on a central factor this is an invariant form, since the literal adjoint trace there would vanish. The connection has integral flux $[f/(2\pi)]=m$. The coupling is $\tau=\theta/(2\pi)+4\pi i/g^2$. Use the supercharge of [KAHLER §1](KAHLER.md#1-a-statement-with-a-specified-regulator-and-observables). Let $a$ be the connection, $c$ its gauge ghost and $s$ the gauge differential plus this supercharge.

In the twisted components of [CDFK (3.11)–(3.15)](https://arxiv.org/pdf/1407.2598#page=19),
$$
\begin{aligned}
 &s c=0,\quad s a_{\bar i}=\partial_{\bar i}c,\quad
 s\mathcal L_{\bar i\bar j}=4f_{\bar i\bar j},\\
 &s a_i=\widetilde{\mathcal L}_i+\partial_i c,\quad
 s\widetilde{\mathcal L}_i=0,\qquad
 s\mathcal L=\mathcal D,\quad s\mathcal D=0,\qquad
 \mathcal D=D+\tfrac12 J^{\mu\nu}f_{\mu\nu}.
\end{aligned}
$$
Here $\mathcal L,\mathcal L_{\bar i\bar j},\widetilde{\mathcal L}_i$ are fermions, $D$ is the ordinary auxiliary and $J^\mu{}_\nu$ is the complex structure, with $J^i{}_j=i\delta^i{}_j$. The ghost has gauge degree one. The gaugino slots $\mathcal L,\mathcal L_{\bar i\bar j}$ have R charge one and $\widetilde{\mathcal L}_i$ has R charge minus one. Thus $s$ raises gauge degree minus R charge by one. The identities $s^2=0$ follow from commuting partial derivatives and the auxiliary transformation. Fix a reference connection with harmonic curvature $2\pi m_{\rm harm}$. Then $a-a_{\rm ref}$ is a global one-form.

The physical action is exactly the sum of the variation in [CDFK (3.34)](https://arxiv.org/pdf/1407.2598#page=24) and a sector constant. Explicitly,
$$
\begin{aligned}
 S_{\rm YM}
 &=s\left[
 \frac{\tau-\bar\tau}{8\pi i}\int_M\sqrt g\,d^4x
 \left(\tfrac14\mathcal L^{ij} f_{ij}
     -\tfrac12\mathcal L\mathcal D+i g^{i\bar j}\mathcal L f_{i\bar j}\right)\right]
 -2\pi i\bar\tau\ \frac1{16\pi^2}\int_M f\wedge f.
\end{aligned}
$$
Indeed $s f_{i\bar j}=-\partial_{\bar j}\widetilde{\mathcal L}_i$ and
$s f_{ij}=\partial_i\widetilde{\mathcal L}_j-\partial_j\widetilde{\mathcal L}_i$.
The fermion terms are therefore
$-\mathcal L^{ij}\nabla_i\widetilde{\mathcal L}_j/2+i g^{i\bar j}\mathcal L\nabla_{\bar j}\widetilde{\mathcal L}_i$ inside the coefficient. The capital $J$ term in $\mathcal D$ equals $i g^{i\bar j}f_{i\bar j}$. Expanding the two auxiliary contributions cancels the cross term in $D$. For $f=f_{\mu\nu}dx^\mu\wedge dx^\nu/2$ the alternating tensor gives four times $f\wedge f$, so the instanton density in the source integrates to $m^2/4$, with $m^2$ the intersection pairing. The printed coupling multiplying it is **$\bar\tau$**. For a real primitive $(1,1)$ curvature the density is negative, and the resulting Euclidean kinetic weight decays.

Lift the substitution to the cotangent slots and shift by the derivative of the primitive in brackets. It is invariant, contains no antifields and is globally defined. No higher bracket or quantum Jacobian is present. The $(a_i-a_{{\rm ref},i},\widetilde{\mathcal L}_i+\partial_i c)$ and $(\mathcal L,\mathcal D)$ pairs and their duals reverse algebraically. The remaining base is
$$
 \Omega^{0,0}\ \xrightarrow{\bar\partial}\ \Omega^{0,1}\
 \xrightarrow{\bar\partial}\ \Omega^{0,2}
$$
with constant curvature term $2\pi m_{\rm harm}^{0,2}$ in the last map. The component there is $\mathcal L_{\bar i\bar j}/4$. Keep its cotangent complex as well. On positive modes the reversal is $\bar\partial^\dagger$ divided by the Dolbeault Laplacian. The Laplacian commutes with $\bar\partial$, so the anticommutator is the identity minus harmonic projection. A nonzero harmonic curvature term makes the polynomial complex acyclic. Indeed pair the harmonic $\mathcal L^{0,2}$ with a linear functional taking value one on $8\pi m_{\rm harm}^{0,2}$. Its variation is one. Otherwise the complex is the cotangent Dolbeault theory of a holomorphic line in this class. Its harmonic connection deformations are $H^{0,1}(M)$ modulo the projected large-gauge lattice $2\pi H^1(M,\mathbb Z)$.

This linear field and antifield calculation is exact on any cutoff containing complete eigenspaces and the corresponding duals. On a Kähler surface the de Rham Laplacian restricts to twice the Dolbeault Laplacian on forms. The derivatives, type, metric contractions and $J$ commute with that cutoff. Gauge-fix nonconstant gauge parameters and divide by constant automorphisms, removing the constant ghost and its dual. Lorenz gauge and the free cotangent homotopy give two Gaussian choices on positive modes. For insertions apply the Wick pairing exponential on each side of the linear map, inverting the target one, as in [the three-dimensional calculation](SEIFERT.md#2-mode-comparison-with-all-zero-modes-retained). Equivalently, for two contractions $h_0,h_1$ on the acyclic complement the closed difference is the commutator with $h_0(h_1-h_0)$ since $s h_0+h_0 s=1$ there. Averaging the generator with its BV transpose gives the required pairing symmetry. Wick contractions commute with each other, so this identity extends to every polynomial source. There is no interaction and no field-dependent determinant. The scalar zero mode of the auxiliary pair still requires a choice of integration object.

## 2. Which sector weights are physical?

Write $\mathcal L_0,D_0$ for the averages of $\mathcal L,D$ over $M$, and set
$$
 C=\frac{1}{\mathrm{Vol}(M)}\int_M\frac12J^{\mu\nu}f_{\mu\nu}\sqrt g\,d^4x .
$$
Here $C$ is a real sector constant since $J$ is parallel and $M$ closed. Thus $s\mathcal L_0=D_0+C$, $sD_0=0$. The physical contour for the auxiliary is imaginary. Eliminating $D$ by its ordinary equation **before** twisting leaves a constant variation $C$ on the harmonic gaugino. In contrast, the complex polynomial change to $\mathcal D$ works for every $C$. Algebraic elimination alone cannot specify a compact integration cycle.

Take $H^{0,1}=H^{0,2}=0$ as in [KAHLER](KAHLER.md), and restrict for now to torsion-free integral cohomology. There is one constant gaugino and no other harmonic fermion. This follows directly from the two derivative blocks in §1. On a positive $(1,0)$ mode the two blocks are the divergence and the $(2,0)$ curl, with joint squared norm after removing their constants the $\partial$-Laplacian. The only unsaturated fermion is therefore $\mathcal L_0$. The vacuum integral is zero. To compare nonzero quantities, in the sectors $C=0$ insert the current
$$
 \mathcal L_0\ \delta_{\mathbb R}(D_0/i).
$$
Here $\delta_{\mathbb R}$ is the ordinary Dirac delta on the stated real contour. The current is $s$-closed because multiplication by $D_0$ kills the delta. It evaluates the constant pair at the origin under Berezin and ordinary integration, exactly realizing the deletion of that pair. Equivalently one can remove its Gaussian and its unsaturated fermion in the measure. Its value cancels from all the following ratios. To regard this as one insertion on the entire flux sum multiply by the indicator of $C=0$. In the other sectors $(D_0+C)^{-1}$ is smooth on the contour. Multiplication by $\mathcal L_0/(D_0+C)$ contracts the smooth zero-mode complex there. Translating a real contour to $\mathcal D=0$ without retaining this distinction gives a different observable.

Every harmonic real two-form here is of type $(1,1)$. The contraction with $J$ is a harmonic scalar, hence constant. Therefore $C=0$ means precisely primitive curvature, or $*f_{\rm harm}=-f_{\rm harm}$ in complex orientation. In these sectors the physical ratio to zero flux follows directly from (2.32). For $f=2\pi m_{\rm harm}+da'$ the cross term vanishes by harmonicity, and $\int_M f\wedge f$ has no fluctuating part by Stokes. The adjoint of $U(1)$ is trivial. The gauge determinant, all positive-mode covariances, their ultraviolet subtractions and the zero-mode current are identical in all sectors. Thus at every cutoff this ratio is
$$
\begin{aligned}
 &\exp\left[-\frac{2\pi^2}{\hbar g^2}\int_M m_{\rm harm}\wedge *m_{\rm harm}
               +\frac{i\theta}{4\hbar}\,m^2\right]\\
 &\qquad=\exp\left[\frac{2\pi i\bar\tau}{4\hbar}m^2\right].
\end{aligned}
$$
The right side is the weight of the retained constant of §1. The primitive intersection form is negative definite, so the sum of the ratios converges absolutely for $g^2,\hbar>0$. Correlators of polynomial functions of the harmonic flux follow by multiplication. Local linear and polynomial sources can in addition use the common positive-mode contractions with the reference curvature added on each external curvature slot. This does not identify the absolute vacuum determinant with a nonzero scalar.

## 3. An integral lattice example

Take $M=\mathbb P^1\times\mathbb P^1$ with the two product areas $A_1,A_2$. Let $\omega_1,\omega_2$ be the two pulled-back area forms divided by their respective areas. The harmonic representative $m_1\omega_1+m_2\omega_2$ has
$$
 m^2=2m_1m_2,\qquad
 \int_M m_{\rm harm}\wedge *m_{\rm harm}
 =m_1^2\frac{A_2}{A_1}+m_2^2\frac{A_1}{A_2},\qquad
 C=0\quad\Longleftrightarrow\quad A_2m_1+A_1m_2=0 .
$$
The norm plus the intersection form is $(A_2m_1+A_1m_2)^2/(A_1 A_2)$. If $A_1/A_2$ is irrational only zero remains. If $A_1/A_2=p/q$ in coprime positive integers, the allowed pairs are $(pn,-qn)$. The total saturated integral divided by its zero-flux component is exactly
$$
 \sum_{\substack{n\in\mathbb Z\\\mathrm{primitive\ line\ bundles}}}
       \exp\!\left[-\pi i\bar\tau\,p q n^2/\hbar\right].
$$
Primitivity here means zero Kähler contraction. Dependence on the product areas enters through the selected current. The compact result does not assert a jump of the uninserted partition function.

The field-independent sector comparison is unchanged by dimensionally regulating the common nonzero-mode kernels in a local frame and matching the same kinetic and topological couplings. There is no BMHV momentum integral in the lattice sum. A finite change of the topological coupling would change these weights even though its variation on compactly supported flat perturbations vanishes.
