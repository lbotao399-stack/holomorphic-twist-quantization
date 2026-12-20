# Simultaneous supertranslations for reductive groups

[Source locality](SOURCES.md) · [Shift](SHIFT.md) · [Jet contraction](DESCENT.md) · [Fixed-charge normal form](MATCHING.md) · [Matrix and weight checks](tests/check_full.py) · [Output](tests/full.log)

**Theorem.** On flat space take the vector and chiral multiplets with auxiliaries of Paper I, a compact group, vanishing symmetric cubic gauge trace and gauge-invariant polynomial superpotentials. There is a local perturbative solution for **both** chiralities with the fixed compact action on the fields. Allow the formal interactions of [EXTENSIONS](EXTENSIONS.md) and scalar Fayet–Iliopoulos coefficients on the centre. The tree vertices must be invariant under the full off-shell supersymmetries and have the stated chiral reductions on both axes. No Abelian ghost times a matter $D$-term is discarded by multiplying a cohomology relation by a space-dependent ghost.

The proof uses [Brandt, Lemma 6.6(i), (6.30) at ghost number five](https://arxiv.org/pdf/hep-th/0212070#page=14) only for **free** on-shell vector and chiral multiplets, with the component supersymmetry action and Lorentz-invariant cochains. The invariants under a further compact action can be taken afterwards. The regularization input is the local forest prescription in SOURCES. Everything is formal near the massless free quadratic theory. No background gravity, varying coupling or $R$ connection is introduced.

## 1. Translation sign and free inverse

Use the [Paper I frame](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L20-L26), $\sigma^0=i\mathbf1$. In the [Paper III coordinate table](../papers/III_twist/appendix_conventions.tex#L17-L30) the time axis is reversed. Use Paper I throughout this calculation. Write the commuting full spinor as $(\xi_a,-\bar\xi^{\dot a})$, and use $a^\mu$ for the odd translation ghost. Its coefficient is fixed in [Paper I's action](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L169-L175). Multiplying the two chiral blocks gives
$$
 s_{\rm ext}a^\mu=\bar\xi\gamma^\mu\xi
       =-2i\xi^a(\sigma^\mu)_{a\dot b}\bar\xi^{\dot b},\qquad
 s_{\rm ext}\mathfrak c^A
 =\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C+
  (\bar\xi\gamma^\mu\xi)V_\mu{}^A+a^\mu\partial_\mu\mathfrak c^A .
$$
In the four-component expression $\bar\xi=\xi^{\mathsf T} C$ with the charge form of Paper I. The dotted supersymmetry coefficient is independent of the undotted one. Lorentz ghosts are suppressed by working equivariantly for rotations. Already at zero coupling the coefficient of $\partial_\mu\mathfrak c$ in $s_{\rm ext}^2\mathfrak c$ is the difference between the two displayed translation coefficients. Thus the opposite signs printed together in [Paper III](../papers/III_twist/ch07_all_loop.tex#L20-L25) cannot both be used with $s V=-\partial\mathfrak c+\cdots$ and the positive translation action. The fixed chiral restriction is unaffected.

Write $D$ here for the action on jets without $a^\mu\partial_\mu$ or differentiation in $a^\mu$. The auxiliary of the vector multiplet retains its field name $D^A$. Include the shift $i_w$ and the rotation term in the nonminimal arrow. Thus
$$
 D\mathfrak c'_A=B'_A,\qquad
 DB'_A=-(\bar\xi\gamma^\mu\xi)\partial_\mu\mathfrak c'_A+(R_w\mathfrak c')_A,\qquad
 D^2=R_w-(\bar\xi\gamma^\mu\xi)\partial_\mu .
$$
Here $B'_A=\kappa_{AB}B'^B$. For the vector multiplet use Paper I's $Q_\xi V,Q_\xi\lambda,Q_\xi D^A$. For matter, the two chiralities together give, with matrix actions in their displayed order,
$$
\begin{aligned}
 Q_\xi\phi&=-i\sqrt2\,\xi^a\psi_a,&
 Q_\xi\bar\phi&=i\sqrt2\,\bar\xi^{\dot a}\bar\psi_{\dot a},\\
 Q_\xi\psi_a&=-i\sqrt2\,\xi_a F-\sqrt2\,\bar\xi^{\dot b}\nabla_{a\dot b}\phi,&
 Q_\xi\bar\psi_{\dot b}&=-i\sqrt2\,\bar\xi_{\dot b}\bar F+\sqrt2\,\xi^a\nabla_{a\dot b}\bar\phi,\\
 Q_\xi F&=-\sqrt2\,\bar\xi^{\dot b}\nabla_{a\dot b}\psi^a
            +2g\bar\xi^{\dot b}\bar\lambda_{\dot b}{}^A t_A\phi,&
 Q_\xi\bar F&=-\sqrt2\,\xi^a\nabla_{a\dot b}\bar\psi^{\dot b}
            +2g\xi^a\lambda_a{}^A\bar\phi t_A .
\end{aligned}
$$
The $Q_-$ entries are [Paper I, (s09:eq:var)](../papers/I_dr_axiomatic/sections/s09_general.tex#L38-L54). The free calculation in [check_full.py](tests/check_full.py) uses four independent derivative symbols and four independent supersymmetry coefficients. Before adding the translation, all $20^2$ entries of the square equal $-(\bar\xi\gamma^\mu\xi)\partial_\mu$ times the identity.

For the nonlinear check use
$$
 Q_\xi V_{a\dot b}=2\xi_a\bar\lambda_{\dot b}+2\lambda_a\bar\xi_{\dot b}.
$$
For example the two additional terms in $Q_\xi^2\psi_a$ are
$$
 -2i\sqrt2g\,\xi_a\bar\xi^{\dot b}\bar\lambda_{\dot b}{}^A t_A\phi
 +i\sqrt2g\,\bar\xi^{\dot b}(Q_\xi V_{a\dot b}{}^A)t_A\phi=0 .
$$
The dotted equation interchanges the two slots and puts the generator on the right. The remaining free symbol identities become covariant, giving $-(\bar\xi\gamma^\mu\xi)\nabla_\mu$ on scalars and spinors. In the vector variation the same Clifford product now gives $-(\bar\xi\gamma^\nu\xi)f_{\nu\mu}$, and the bilinear contraction of the variation of $V$ with $\bar\xi\gamma^\mu\xi$ is zero by the two-spinor antisymmetries. On the gaugino use $Q_\xi f_{\mu\nu}=\nabla_\mu Q_\xi V_\nu-\nabla_\nu Q_\xi V_\mu$, again the free single-derivative calculation. The field-dependent ghost term converts all these translations to ordinary derivatives. The terms multiplying the undifferentiated gauge ghost cancel by equivariance and Jacobi. With the shift they leave $R_w$. Finally $D^2-R_w+(\bar\xi\gamma^\mu\xi)\partial_\mu$ commutes with $D$. Applying it to the spinor equations just proved forces its value on every auxiliary to vanish, since multiplication by an independent commuting spinor component is injective. The invariant superspace action has zero integrated variation. The dual arrows follow by cotangent lift and differentiation of that identity.

Use the full linear differential in the reference theory, including the linear $V_\mu\mathfrak c^\ddagger$ vertex and the nonminimal translation term. Keep $w$ in the interaction as in SHIFT. On the flattened gauge graph the translation Hamiltonian has one antifield in each term, since the gauge fermion is translation invariant. Consequently the linear variation of the gauge-fixed quadratic action vanishes. Its Hessian inverse satisfies $[\partial_{P_4},Q]=\Delta_{\rm BV}$ by the same two-field and field-antifield calculation as in SOURCES. The only nonzero square of $Q$ is translation. Translation commutes with Wick pairing. On a translation-invariant interaction its integrated action is zero. On arbitrary tests its square differentiates the external fields. In particular the shifted master field squares to rotation plus this translation and vanishes upon squaring on invariant bulk vertices.

One can use the physical inverse in homogeneous position-space subtraction or the lifted dimensionally continued coefficients. At zero antifields the new terms on the graph are a $\mathfrak c'\lambda$ mixing linear in the rigid spinors and a $\mathfrak c'\partial\mathfrak c'$ term quadratic in them. A chain linking two such terms through an antighost cannot continue since the antighost pairs only with a ghost. Two mixing insertions can meet through a gaugino line. This terminates the inverse at rigid degree two. For the continued reference prescription keep the full free denominators and the lifted physical slots. In a lifted spinor line the single hatted gamma vanishes by $u^{\mathsf T}\hat C\Gamma^m u=0$. The free brackets and propagators have the constant $R$ grading with opposite charges of the two supersymmetry ghosts. One may also continue the four-dimensional numerator coefficients after completing the free inverse, keeping the same physical inverse. On the chiral axis use precisely the lifted inverse of SHIFT for the two-line cancellation. Any evanescent difference in extending these coefficients away from that axis is a finite local comparison after subtracting all subgraphs. Restoring Paper I's prescribed interaction and inverse at $w=0$ uses the map of SOURCES, also for the sources. The constant grading may then require conjugation.

## 2. What the shifted fixed-charge quantizations can change

At first take only dimensionless interactions. Use the homogeneous reference prescription in §1 and common $r_I=2/3$. At $\bar\xi=0,\ \xi^-=1,\ \xi^+=0$, any shifted solution through order $n-1$ extends through order $n$.

To prove this, run the fixed-ghost canonical flows to retained coordinates. The reference is $I_{\rm hol}+\chi_w$. The shifted equation holds by [SHIFT §3](SHIFT.md). Suppose the lower terms already have this form with a corrected invariant cubic. The first difference from the reference is a tangent cocycle. The shifted pair contraction works also on integrated jets, so restrict this cocycle to the retained variables. There the tree differential is the free differential plus the bracket with $I_{\rm hol}$ plus $i_w$.

Use [MATCHING §1](MATCHING.md) first at the lowest power of $w$, then in increasing field number at that power. A factor of $w$ contributes $(2,0,2)$ to degree, twisted spin and weight. Thus it counts as two ghost slots in the balances, with no exterior symbols or momenta. At degree zero there is only **one** additional content,
$$
 \int\Omega\wedge[\mu^B{}_A\mathfrak b_B w^A]_{(0,2)}
             =i_w\mathcal G(\mu).
$$
At degree minus one there are no additional contents. These assertions follow from the three count equations with $p_{\mathfrak c}$ replaced by $p_{\mathfrak c}+2\#w$. Field-free densities at these weights vanish. The possible two-derivative terms still integrate to zero.

At $w=0$ remove free boundaries successively in field number. This leaves a cubic. At $w$-degree one, before field number two, remove boundaries in the same way. Subtract the full differential of $\mathcal G(\mu)$ to remove the displayed one-field term. This changes only the gauge and representation part of the cubic at $w=0$. In field number two the new equation says that $i_w$ of this remaining cubic is a free boundary. It is a derivative-free superfield integral, so its coefficients vanish. The independent slots are $w^B\mathfrak c^C\mathfrak b_A$ and $w^A\gamma_J\beta^I$. This sets both the bracket correction and the representation correction to zero, without division by $g$. The invariant potential remains. No higher $w$-degree can contribute by the same count. At each loop order take the generators just found as the initial terms of the shifted flows. The full flows preserve the equation and are invertible. The reference with any corrected invariant potential extends to all orders by the bulk calculation, proving the assertion by induction. This argument controls arbitrary **lower** shifted solutions and does not require choosing the same lower normalizations in two anomaly calculations.


**Arbitrary dimensions.** Replace the marginal count by [NORMAL §§1–2](NORMAL.md). It proves the same extension assertion on the chiral axis for dimensionful couplings. An Abelian Fayet–Iliopoulos term uses $Q_-\lambda_+^A=-D^A+i f_{+-}{}^A$ on the centre. The curvature term integrates to zero and the shifted nonminimal part commutes with $\int\lambda_+^A$. Thus the extra term has a field-only tree shear. For the other axis use the orientation reversal of coordinate $2$, which transposes each $\sigma^\mu$, interchange $\xi^a$ and $\bar\xi^{\dot a}$ and exchange the two lower gaugino spinors. Take $D^A\mapsto-D^A$, the matter representation to its dual with generators $-t_A^{\mathsf T}$, and
$$
 (\phi,\psi,F)\longleftrightarrow(\bar\phi,-\bar\psi,-\bar F).
$$
The derivative terms transform by transposing the two slots, the gauge term in $Q_\xi F$ picks the minus of the dual generator, and the two chiral densities exchange with $W\longleftrightarrow-\bar W$ in the component convention of Paper I. The [matrix check](tests/full.log) verifies the free intertwining in every entry. This is a change to a theory with the exchanged coefficients. No parity invariance of the starting theory is used. The dual cubic trace also vanishes. Hence the extension assertion holds on either axis. The argument can use a single reference prescription on both axes, since the lifted free inverse is exchanged by the same reflection.

## 3. The unrestricted two-chirality obstruction

On point jets form the differential
$$
 D+a^\mu\partial_\mu+(\bar\xi\gamma^\mu\xi)\frac{\partial^L}{\partial a^\mu}.
$$
Its square is $R_w$. Work on invariants. The translation ghosts have ghost number one and dimension $-1$. Two facts are needed.

**Point cohomology in total ghost number five vanishes.** First at free order filter by the number of rigid spinors and translation ghosts. The zeroth piece is the shifted resolution of [DESCENT §1](DESCENT.md). Its cohomology is concentrated at gauge ghost number zero. The next differential is the supertranslation differential on invariant on-shell jets. The physical generators of this algebra are the independent curvature and matter jets, the gaugini and their derivatives, subject to Bianchi and free equations. These are exactly the free tensor variables in [Brandt, Lemma 6.6, proof at (B.33)](https://arxiv.org/pdf/hep-th/0212070#page=35), without linear multiplets. For this application one takes free photons and neutral free chirals first, and then the constant compact group on their multiplicities. The field rephasings and interchange of the Euclidean time frame conjugate the linear supersymmetry complex. Equation (6.30) gives zero at ghost five. Compact averaging preserves exactness. Higher rigid pieces cannot give new classes since the preceding page is supported in one gauge degree. For interactions solve successively in their formal coefficients. At the first unremoved order the free point cocycle has the just-proved primitive, and its subtraction starts the next order.

All filtrations used here are bounded at a fixed perturbative coefficient, dimension and total ghost number. For example the sum of dimension and $3/4$ times ghost number is positive on the commuting rigid spinors, gauge ghosts, $w$, physical fields and antifields, including the gauge-ghost antifield. The four translation ghosts are exterior. Fix the couplings first. This also justifies working with polynomial jets rather than convergent series in momentum.

**Descent with constants.** Suppose the bulk equation holds through loop order $n-1$. Its order-$n$ residual is closed under the integrated classical shifted differential, by squaring the master field. Denote an integrated representative density by $O_n$. Start a translation-ghost polynomial of total ghost number five and dimension zero with
$$
 a^0a^1a^2a^3\,O_n .
$$
Here the four superscripts are the four spacetime components. Complete it downwards in translation degree. The $a^\mu\partial_\mu$ equation in degree four is precisely integrated closure. In degree $p<4$ the residual is horizontally closed by the previous equations and the square identity. For terms of positive field number use the explicit horizontal contraction of DESCENT §2. Thus the only unsolved terms can be independent of fields. At translation degree $p$ a constant coefficient in this polynomial differential would have total ghost number six and dimension zero, hence
$$
 2\#w+p+\#(\xi,\bar\xi)=6,\qquad
 [\text{couplings}]-p-\tfrac12\#(\xi,\bar\xi)=0 .
$$
Here the square brackets denote the engineering dimension of the accompanying coupling monomial. With nonpositive coupling dimensions the only possibility is three $w$'s. In general, rotation invariance still leaves very few terms. The commuting spinors give the symmetric powers of the two defining spin representations. The translation ghosts give the exterior powers of the vector representation. Equating their two spins and imposing the ghost count gives

| $p$ | spins of $\Lambda^p$ | required numbers of $(\xi,\bar\xi)$ | allowed $\#w$ |
|---:|---|---|---|
| 0 | $(0,0)$ | $(0,0)$ | 3 |
| 1 | $(1/2,1/2)$ | $(1,1)$ | none |
| 2 | $(1,0),(0,1)$ | $(2,0),(0,2)$ | 1 |
| 3 | $(1/2,1/2)$ | $(1,1)$ | none |
| 4 | $(0,0)$ | $(0,0)$ | 1 |

For this general case one can begin the descent with closure modulo constants, keeping a possible field-free top term. Such constants have zero horizontal derivative. The point differential on them is just $(\bar\xi\gamma^\mu\xi)\partial^L/\partial a^\mu$. If some higher constant residual would prevent the next horizontal equation, applying the square shows that its translation-ghost derivative is horizontally exact. A field-free horizontal boundary is zero. In particular the last row is impossible, since this derivative of $a^0a^1a^2a^3$ is nonzero. The two degree-two terms are closed, by contraction of a commuting spinor with itself. One may therefore complete the descent, retaining just the constant residuals in degrees two and zero. Equivalently, at each step split the horizontal equation into its field-free and positive-field parts before applying the homotopy. All field-free terms retained here are genuine possible obstructions, including the $w\xi^2$ and $w\bar\xi^2$ terms of coupling dimension three.

## 4. Detecting all constants and constructing the primitive

Restrict to the chiral axis of §2, keeping $w$. Differentiation in $a$ now vanishes. Section 2 supplies an extension through order $n$ there. Thus the top density $O_n$ on that axis is a classical shifted boundary modulo a divergence. Subtract the point differential of the corresponding degree-four and degree-three translation components. This removes the top of the descent without changing its constant residual.

Whenever all higher components have been removed, the equation at the next degree is a horizontal derivative equal to the possible constant there. A horizontal derivative on jets has zero field-independent part. Thus this constant vanishes, and the horizontal kernel below degree four consists of horizontal boundaries and constants. Remove the boundary by subtracting a point differential and drop the constant, which has zero differential on the axis. Continue to degree zero. In particular the residual cubic in $w$ and the term in $w\xi^2$ vanish. The latter has zero contraction with one fixed nonzero spinor for **all** independent $a^\mu$, so rotation covariance or the spin-one representation forces the entire coefficient to vanish. Restriction to the other axis kills the $w\bar\xi^2$ term. This step uses no injectivity of chiral restriction on the ordinary unshifted anomaly space.

The completed polynomial is now closed. Point cohomology in total degree five gives a primitive of degree four. Its coefficient of $a^0a^1a^2a^3$ is the integrated primitive of $O_n$. The term $a^\mu\partial_\mu$ contributes only a divergence at the top, and differentiation in $a$ cannot reach degree four. The **negative** of that primitive at order $\hbar^n$ solves the bulk equation one order further.

Induct in loop order, preserving the homogeneous dimension and rotation covariance by projection. At the end set $w=0$ and use the finite BMHV or heat comparison. Setting $w=0$ commutes with the equation, since $i_w$ differentiates only the gauge ghost. Lorentz identities follow from covariance of the action, tensor sources and subtraction. Restore the translation ghost by its Hamiltonian and the displayed coefficient derivative. Its Hamiltonian is terminal on the translation-invariant gauge graph, exactly as for $H_w$ in SHIFT. The physical solution now has the full rigid Ward family. Its chiral restriction, including its point operators, uses [NORMAL §3](NORMAL.md) and [OPERATORS](OPERATORS.md).

This proves existence with a selectable top potential. A fixed minimal subtraction prescription still needs its finite restoration and matching coefficients. There is no assertion that each arbitrary single-charge normalization lifts unchanged to both chiralities.
