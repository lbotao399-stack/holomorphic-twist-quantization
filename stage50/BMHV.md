# Untwisted supergravity in BMHV dimensional regularization

[Physical action](PHYSICAL.md) · [Symbol computation](symbols.py) · [Output](symbols.log) · [Comparison](QUANTUM.md)

## 1. Free inverse before the shift

Wick rotate the flat symbols. Take a symmetric vierbein gauge for the local Lorentz transformations, de Donder gauge for the metric, and the multiplier gauge $\partial^\mu\psi_\mu=0$ and its conjugate for local supersymmetry. Use the de Donder gauge function $\partial^\nu u_{\mu\nu}-\partial_\mu u^\nu{}_\nu/2$ on the metric perturbation $u$, with the minimal kinetic gauge parameter. Equivalently complete the square of this function in the quadratic Einstein action. Keep the multiplier by undoing this square when varying a source. The Lorentz gauge is algebraic. Its ghost row also contains an antisymmetric derivative of $C^\mu$, removed by a triangular change of Lorentz ghost at the free level. All these gauges are linear in the original fluctuations. The diffeomorphism and supersymmetry ghost symbols are Laplacians because their free variations are the symmetrized gradient and the gradient. The multiplier and antighost include both chiralities in the latter case.

The de Donder operator is the scalar Laplacian times trace reversal on symmetric tensors, with the kinetic coefficient from $M_{\rm Pl}^2 R/2$. Trace reversal squares to one in the physical four slots. Thus its inverse has one scalar denominator. The auxiliary and flattened algebraic blocks have constant inverses. Retain the Hessian coefficients of (5.2), including $-3M_{\rm Pl}^2/16$ on $M,\bar M$.

For the gravitino use the full first-order Hessian including its multiplier. Its vector-spinor block is the Rarita–Schwinger symbol, a constant multiple of $\gamma^{[\mu}\gamma^\rho\gamma^{\nu]}\bar p_\rho$ in Dirac notation. This follows also by substituting (B.2), (B.4) and (B.5) in (5.2): the bilinear with one derivative is invariant under $\psi_\mu\mapsto\psi_\mu+\partial_\mu\xi$ on both slots, so the three vector indices are completely antisymmetric. At fixed chirality the Hodge dual is the single Pauli vector. Use the actual kinetic coefficient, or equivalently take the second variation of (5.2) when forming the block. To exhibit the inverse remove the constant kinetic and multiplier maps on its rows. Rotate the physical Euclidean momentum $\bar p$ to direction four. On the orthogonal three-plane the vector block is
$$
 |\bar p|\gamma_4(\delta_{ij}-\gamma_i\gamma_j),\qquad
 (\gamma_i\gamma_j)^2=3(\gamma_i\gamma_j)
$$
where the square is matrix composition in the transverse metric. Its inverse after the Clifford factor is $\delta_{ij}-\gamma_i\gamma_j/2$. The longitudinal direction pairs isomorphically with the multiplier with symbol $|\bar p|$. Covariantly insert the transverse projector
$$
 P_\mu{}^\nu=\delta_\mu^\nu-\bar p_\mu\bar p^\nu/\bar p^2 .
$$
On the transverse block the inverse after restoring the momentum factor is
$$
 \left(P_\mu{}^\nu-\tfrac12 P_\mu{}^\rho\gamma_\rho
                      \gamma^\sigma P_\sigma{}^\nu\right)
          \frac{\gamma^\lambda\bar p_\lambda}{\bar p^2}.
$$
The term with two projected momenta uses $(\gamma^\lambda\bar p_\lambda)^2=\bar p^2$. The off-diagonal inverse entries are $\bar p_\mu/\bar p^2$ and its transpose, with zero multiplier-multiplier block. Thus, writing $K$ for the original chiral cross Hessian, $N=(\bar p^2)^2K^{-1}$ is **polynomial**. Constant row factors are restored in the inverse on the opposite side. The two lists for the cross Hessian consist of a gravitino and the multiplier of the opposite row, and their conjugates. Use the reverse graded transpose for the reverse line. The test uses both Clifford chiralities.

## 2. Local sterile continuation

In the Breitenlohner–Maison–'t Hooft–Veltman split take $d=4-2\epsilon$, $p=\bar p+\hat p$. All vierbein, Pauli, alternating and chirality slots are physical. The hatted metric trace is $-2\epsilon$. Continue the scalar Laplacian denominators to $p^2$, keeping their physical numerators. For the first-order pair the following polynomial Gaussian realizes the precise open line $N/(p^2)^2$.

At positive integral hatted dimension use a hatted Clifford factor $X=\hat p\wedge+\iota_{\hat p}$, so $X^2=\hat p^2$. It acts on a separate exterior space, with physical vertices in degree zero. In this block multiplication it is an auxiliary matrix commuting with the four-dimensional coefficients. The split Dirac realization of a hatted generator is the physical chirality matrix tensored with the auxiliary generator. It anticommutes with physical Dirac matrices and commutes with chirality. With $f=p^2+\bar p^2$ one has
$$
 \begin{pmatrix}K&X\\-fX&N\end{pmatrix}
 \begin{pmatrix}N&-X\\ fX&K\end{pmatrix}
 =\big((\bar p^2)^2+f\hat p^2\big)1=(p^2)^2\,1 .
$$
The identity maps multiplying $X$ act on the respective output and input spaces. Pair the reverse blocks by the graded transpose at reversed momentum. Both off-diagonal entries vanish at zero hats. Their different derivative orders are allowed because this is a cross Hessian. There are no interactions in the sterile sector. Normalize away the free vacuum Gaussian before continuing the contracted hatted metrics. The missing identity on a compressed product is
$$
 K\frac{N}{(p^2)^2}-1=-\frac{\hat p^2(p^2+\bar p^2)}{(p^2)^2}\,1 .
$$
For a scalar denominator the analogous difference is $-\hat p^2/p^2$. These identities specify a BMHV **prescription**. Finite local changes are required to compare another evanescent completion.

The equations on physical slots must be continued together with the antifield couplings. For example the quadratic gravitino inverse above by itself does not compute a Slavnov breaking. If $\mathcal V_d$ denotes the interactions, arbitrary composite sources and counterterms, $Q_d$ the linear variation from the full continued quadratic BV action, $\partial_{P_d}$ the Wick pairing and $\Delta_d$ the canonical BV contraction, the Ward insertion before subtraction is
$$
 \left(Q_d\mathcal V_d+\tfrac12\{\mathcal V_d,\mathcal V_d\}_d
             -\hbar\Delta_d\mathcal V_d\right)e^{-\mathcal V_d/\hbar}
 +\hbar^2\big([\partial_{P_d},Q_d]-\Delta_d\big)e^{-\mathcal V_d/\hbar}.
$$
Contract by $\exp(\hbar\partial_{P_d})$. This follows by commuting $Q_d$ once, as in [Stage 43 §3](../stage43/SOURCES.md#3-what-to-insert-in-bmhv). Keep hatted momenta on proper counterterms through attachment. A differentiated source varies its own lift and every subtraction in this expression. The second term includes the free master defect even when all vertices have strictly physical indices.

## 3. Action and insertion power counting

Use massless logarithmic subtraction with no positive powers of a new mass in the local coefficients. The dimensionally continued measure uses the usual scale to the power $2\epsilon$ per loop. The scale produces logarithms. Work on compact tests and take homogeneous ultraviolet coefficients after separating infrared regions. A line joining dimensions $d_1,d_2$ in Table 2.1, with the dual bookkeeping of [PAIRING](PAIRING.md), has momentum degree $d_1+d_2-2$ and Planck factor $M_{\rm Pl}^{-2}$. For instance the metric line has degree $-2$, the gravitino line $-1$, and the auxiliary line zero. The commuting supersymmetry ghost has dimension $-1/2$, its antighost $1/2$ and its multiplier $1/2$. The diffeomorphism ghost and antighost have dimensions $-1,1$. The algebraic Lorentz antighost has dimension two.

For $e$ internal lines, $v$ vertices and loop order $L=e-v+1$, the density degree including external fields is
$$
 4L-2e+2v=2+2L,\qquad
 M_{\rm Pl}^{2v-2e}=M_{\rm Pl}^{2-2L}.
$$
A single unintegrated operator of dimension $D$ in place of one bulk vertex gives $D+2L$, with the corresponding Planck factor $M_{\rm Pl}^{-2L}$ relative to that operator. A lower counterterm adds twice its loop index to the degree and subtracts twice it from the Planck exponent. Thus the same formulas hold with total loop index. The dimension-zero vierbein is handled by completing in field number. For a connected graph without one- or two-valent insertions the number of vertices is at most $2L-2$ plus the external valence. Lower counterterm insertions are bounded by their loop indices. Terms in one field with derivatives integrate to zero, and a cosmological or auxiliary tadpole has the wrong degree. No mass deformation of the vacuum is needed in this prescription.

Use Taylor forests at each fixed arity and loop order, with the exact bounds just computed. Applied to all source diagonals, the proof of [Stage 43 §§1–2](../stage43/SOURCES.md#1-source-jets-and-ultraviolet-locality) gives a local master field $D_{\rm loc}$ with $dD_{\rm loc}(D_{\rm loc})=0$. Here the first $d$ means the derivative as a function of the interaction. The argument uses the canonical physical Gaussian identity at separated supports after renormalizing proper subgraphs, not a $d$-dimensional supersymmetry identity. The open chiral pairings and all the physical vertices conserve constant R weight. This global selection rule does not assert a conserved local R current in an arbitrary gravitational background.

## 4. Restoration before the twist

At order $L$ the first remaining breaking has ghost number one and is closed modulo a divergence by the square identity. Use [Brandt Table 9.1 and §§9,11,12](https://arxiv.org/pdf/hep-th/9609192#page=37). Types II, IVa, Va and Vb need an Abelian gauge generator. Types III, IVb, Vc, Vd and Ve need the new minimal two-form. Type I needs an invariant cubic. Each simple summand of the complex Lorentz algebra is $\mathfrak{sl}_2$. On its diagonal Cartan the Weyl reflection changes the sign of the coordinate. On the product the reflections are independent, so every invariant homogeneous polynomial of degree three vanishes on the dense semisimple set. There is no Yang–Mills factor here. The vierbein is in one formal chart and the spacetime patch is contractible.

One must also keep the primitive translation invariant. Descend at positive field number with the total-momentum contraction in [Stage 43](../stage43/DESCENT.md#2-integrated-counterterms). A field-free obstruction cannot have positive ghost number in this unshifted theory. On local total forms with no explicit $x$, the shift $C^\mu\mapsto C^\mu+dx^\mu$ identifies $s+d$ with $s$ on point jets tensored with constant exterior forms. The removable frame and connection pairs leave only tangent tensors and generalized connections. Consequently the residual spacetime rotation action on point cohomology is trivial, since the world slots have all been converted by the frame and local Lorentz rotations act by the ghost homotopy. Explicitly the infinitesimal tangent rotation is the commutator of $s$ with the corresponding Lorentz-ghost derivative on these variables. The only invariant constant forms are in degrees zero and four. The degree-four contribution would require point ghost number one, absent by §6.3, Table 6.1 for pure old minimal without Abelian factors. Degree zero is the degree-five classification just used. This proves the vanishing also in the translation-invariant scalar sector. Project primitives to the finite-dimensional Lorentz and constant R weight sectors arity by arity and to the homogeneous dimension of §3.

Subtract the resulting local primitive and continue. This gives an untwisted solution to every loop order, with the usual finite invariant action choices. It proves neither ultraviolet finiteness of physical supergravity nor absence of new-minimal or global anomalies.

## 5. Shifting the renormalized answer

Translate the **unfixed** ghost and then use the induced gauge graph. Alternatively expand the bilinear terms created by the shift on the old gauge graph. Its purely physical Hessian there changes only by terms carrying positive powers of $q$. Each such power requires one unit of compensating ordinary ghost number before substitution. Along a free line only the two endpoint ghost numbers can supply it. The inverse expansion therefore terminates. At any fixed arity of a bulk or source coefficient the same bound follows from total ghost number, with prescribed source ghost numbers included. Even a formal series in vierbein fluctuations has only finitely many contributing unshifted arities at each shifted arity and fixed loop and source order.

Translation commutes with the field-independent Wick pairing. The quadratic unshifted action has no nonderivative occurrence of $\xi$ on the flat background. Thus a constant $q$ produces no linear term in it. The same is true of the continued ghost kinetic term. Carry out the insertion and forest identity before setting $q^-=1$. This proves that the shifted solution and all source coefficients are obtained by literal substitution with the bilinear insertions retained. It does not use a restriction of a commuting ghost integral to a point. In particular the term proportional to $\bar M$ in [PHYSICAL §1](PHYSICAL.md#1-shift-before-eliminating-anything) is still in this prescription.
