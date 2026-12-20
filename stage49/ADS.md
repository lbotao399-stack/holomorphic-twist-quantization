# Anti-de Sitter supergravity and its chiral currents

[Ordinary supergravity](GRAVITY.md) · [Cut proof](QUANTUM.md) · [Matrices](ads.py) · [Current sectors](boundary.py)

## 1. Start with the gravitational variables

Use the seven series in [Henneaux, Maoz and Schwimmer (HMS), Table 1 and (2.1)–(2.17)](https://arxiv.org/pdf/hep-th/9910013#page=5). With $\ell$ the anti-de Sitter radius, Newton's constant $G$, coframe $e$ and spin connection $\omega$, the two $\mathfrak{sl}_2$ components and levels are
$$
 A=\omega+e/\ell,\qquad \widetilde A=\omega-e/\ell,\qquad
 k=\ell/(4G),\qquad
 S=S_{\rm CS}[\Gamma]-S_{\rm CS}[\widetilde\Gamma].
$$
In each superconnection add the internal connection and the gravitini as in (2.12). Use the quadratic form $\operatorname{STr}$ of (2.11), and $S_{\rm CS}=(k/4\pi)\int\operatorname{STr}(\Gamma\,d\Gamma+2\Gamma^3/3)$ of (2.14). The component expression uses the factor $i$ for the physical Grassmann pair specified after (2.14). The coframe change is invertible since $e=\ell(A-\widetilde A)/2$. In the bosonic gravitational part, integration along $A(s)=\omega+s e/\ell$, $-1\le s\le1$, gives, modulo a divergence,
$$
 \frac{k}{2\pi}\int_{-1}^1 ds\int
   \operatorname{STr}\!\left(\frac e\ell
     \left(F_\omega+\frac{s}{\ell}d_\omega e+\frac{s^2}{\ell^2}e^2\right)\right)
 =\frac{k}{\pi\ell}\int
   \operatorname{STr}\!\left(e F_\omega+\frac{e^3}{3\ell^2}\right).
$$
This keeps the curvature and cosmological terms of the physical action. A torsion-free anti-de Sitter vacuum gives flat connections in the two factors. Work on a contractible bulk patch in parallel frames. A constant ghost there is a covariantly constant Killing parameter in the original frame.

For a single factor choose a nonzero odd isotropic root generator $q$ of the positive spin weight. In the notation of HMS (2.8) a ghost $v_\alpha R^{+\alpha}$ squares to $v_\alpha\eta^{\alpha\beta}v_\beta\,\sigma^+$ under the superbracket. Choose the vector to be isotropic, and in the families with higher rank choose a single root. Its square vanishes. Shift the commuting local supersymmetry ghost by this value. The resulting internal linear differential on the algebra $\mathfrak g$ is $D=[q,-]$. The other gravitational factor can be left unchanged, or shifted independently. All statements apply to the complexified perturbative theory. The grading is always defined modulo two, with a superconnection coefficient of exterior degree $j$ and internal parity $r$ having parity $1-j-r$ modulo two. A grading derivation giving $q$ weight one gives the corresponding integer rule when its weights are integral.

## 2. Why the interacting action reduces

The reduced metric algebra is
$$
 \mathfrak g_q=\ker D/\operatorname{im}D.
$$
Invariance gives $(\operatorname{im}D)^\perp=\ker D$, so the quotient pairing is nondegenerate. First suppose that representatives form a subalgebra $H$ of the kernel. Then $\mathfrak g=H\oplus H^\perp$ and the second summand is acyclic. In the shifted Chern–Simons action the purely internal quadratic Hamiltonian is the one for $D$. The cubic term with two $H$ slots and one slot in $H^\perp$ vanishes by invariance. The only pure $H$ interaction is the restricted cubic.

Here is a cyclic elimination algorithm. Give a monomial its number of $H^\perp$ slots. Split the acyclic linear differential into paired arrows, reverse them on polynomial coordinates and divide by the positive number of such slots. Its anticommutator with the internal linear differential is one there. At the lowest still mixed polynomial order the master equation makes the mixed Hamiltonian closed for the linear differential. Apply this homotopy and use the resulting primitive as the canonical generator with the sign removing that order. The Hamiltonian bracket of two expressions each with at least two discarded slots still has at least two. The bracket with the residual cubic raises polynomial order and does not lower this count. This proves the induction and the absence of a transferred pure $H$ term of order four or higher. Convergence is in field order about the shifted vacuum.

The construction acts on the finite-dimensional shifted algebra with its even symplectic form from $\operatorname{STr}$, followed by integration of the top exterior component. A pointwise canonical flow on that algebra preserves the de Rham kinetic term modulo an exact form. Indeed the variation of the term is the integral of $d$ applied to its generator. All intermediate generators and interactions are derivative-free on total superfields. For the BMHV continuation one can use the full metric line directly, with no cotangent splitting. For an explicit realization take the cotangent resolution of the hatted exterior complex on the underlying vector space and use the metric to identify its dual copy. On degree zero in the hatted factor the physical linear insertion of the sum of the two copies with coefficients $1,1/2$ gives exactly the original inverse form. Indeed the two same-copy lines are zero and the two cross lines each enter with coefficient $1/2$. The orthogonal difference is sterile. The same computation gives the original canonical contact. This realizes the prescribed inverse without changing its normalization. Only the compressed mixed contraction of [QUANTUM §1](QUANTUM.md#1-continue-the-actual-cotangent-propagator) enters. The physical numerator is the inverse curl with the inverse invariant form for **each** generator. On both sides the zero-loop contact is the physical bracket. The all-loop proof in [QUANTUM §2](QUANTUM.md#2-a-cut-cannot-produce-a-local-correction) uses just the form degrees, locality and the composite origin of vertices. No bound of one emitter, no restriction to trivalent vertices and no property of the color algebra enters that proof. It applies also with one generator insertion. Thus the canonical sequence transports the local quantum solution and bottom representatives. No additional level correction is required in this matched perturbative prescription.

## 3. All seven reductions

The table gives one factor. The surviving quadratic form is the **original induced** form. A row with no surviving generators means an acyclic local sector. The notation $\mathfrak{psl}$ denotes the supertrace-zero matrices modulo their scalar centre in equal dimensions.

| HMS factor after complexification | One-root reduction | Even and odd dimensions |
|---|---|---|
| $\mathfrak{osp}(N\vert2)$, $N\ge2$ | $\mathfrak{so}(N-2)$ | $(N-2)(N-3)/2,\ 0$ |
| $\mathfrak{sl}(2\vert N)$, $N\ne2$ | $\mathfrak{sl}(1\vert N-1)$ | $(N-1)^2,\ 2(N-1)$ |
| $\mathfrak{psl}(2\vert2)$ | two Abelian odd generators | $0,\ 2$ |
| $\mathfrak{osp}(4\vert 2M)$ | $\mathfrak{osp}(2\vert2M-2)$ | $1+(M-1)(2M-1),\ 4(M-1)$ |
| $D(2,1;\alpha)$, simple parameters | one Abelian even generator | $1,\ 0$ |
| $G(3)$ | $\mathfrak{sl}_2$ | $3,\ 0$ |
| $F(4)$ | $\mathfrak{sl}_3$ | $8,\ 0$ |

The internal cohomology agrees with [Duflo–Serganova, Lemma 6.3 and Remark 6.4](https://arxiv.org/pdf/math/0507198#page=10) in the contragredient cases. The following calculations specify the representatives needed by §2.

For $\mathfrak{sl}(2\vert N)$ use the defining module and one odd matrix unit mapping the first odd basis vector to the first even basis vector. Pair these two vectors. The remaining space has dimension $1\vert N-1$. The endomorphism complex splits into its endomorphisms and blocks with a paired input or output. A reversal on one paired slot contracts the latter. The trace map commutes with the differential. When $N\ne2$, the identity has nonzero supertrace both before and after reduction, so the traceless summand reduces to the smaller traceless block, a strict subalgebra. For $N=1$ this block is zero.

For $\mathfrak{osp}$ choose an even isotropic vector $u$ and an odd symplectic vector $v$. The odd operator sends an even vector $x$ to $(u,x)v$ and an odd vector $\xi$ to $-(v,\xi)u$, with the orthosymplectic pairing in parentheses. It preserves the form infinitesimally and squares to zero. A hyperbolic partner of $u$ and a symplectic partner of $v$ form two arrows to $v,u$ up to the stated signs. The remaining orthogonal block has two fewer even and two fewer odd directions. Restrict the endomorphism calculation to the form-preserving summand by the graded adjoint involution. The projector commutes with $D$, so cohomology commutes with it. Extension by zero on the discarded block preserves brackets. For the fourth row choose $u$ a decomposable highest-weight vector under the two $\mathfrak{sl}_2$ factors of $\mathfrak{so}_4$.

For the exceptional algebras use a root vector of weight $\alpha_0$ and its opposite. On any nonzero eigenspace of their bracket the reversal is the adjoint of the opposite generator divided by the eigenvalue. This follows from the graded Jacobi identity. The pair of opposite odd roots and one Cartan pair then contract at weight zero. The remaining Cartan dimension is the rank minus two. The orthogonal roots can be read off as follows, using root lengths only for testing zero pairings.

* In $D(2,1;\alpha)$ the even roots are $\pm2\varepsilon_i$ for $1\le i\le3$ and the odd roots are the eight signed sums of the three $\varepsilon_i$. Their three nonzero squared lengths add to zero. Against the all-plus root, changing one or two signs gives a nonzero pairing. No root besides the chosen pair survives.
* In $G(3)$ let $\varepsilon_1+\varepsilon_2+\varepsilon_3=0$ be the short weights of the seven, with the ratio of their self and distinct pairings $2:-1$. The weight $\delta$ of the spin doublet has the opposite squared length to a short weight. Against $\delta+\varepsilon_1$, the only other orthogonal roots are $\pm(\varepsilon_2-\varepsilon_3)$. The odd weights are $\pm\delta,\pm\delta\pm\varepsilon_i$.
* In $F(4)$ the even roots are $\pm\delta,\pm\varepsilon_i,\pm\varepsilon_i\pm\varepsilon_j$ with $i\ne j$. The $\varepsilon_i$ are mutually orthogonal of equal length and $\delta$ has squared length minus three times that value. Against $(\delta+\varepsilon_1+\varepsilon_2+\varepsilon_3)/2$, among the signed half sums only that pair is orthogonal. The residual roots are precisely the six differences of two $\varepsilon_i$.

The remaining root spaces and their coroots in the last two rows give the strict rank-one and rank-two subalgebras respectively. Their brackets with $q$ vanish because the weight sum is absent. In the first exceptional row choose a Cartan complement in the kernel. This proves the three claims with their inherited metric.

## 4. The projective exception

In $\mathfrak{psl}(2\vert2)$ distinguish the contractible $1\vert1$ pair and the residual $1\vert1$ pair. Write $q,p$ for the opposite odd matrix units on the first pair and $j,l$ for those on the second. Matrix multiplication gives
$$
 q^2=p^2=j^2=l^2=0,\qquad
 [q,p]=1_{\rm first},\qquad [j,l]=1_{\rm second},\qquad
 1_{\rm first}+1_{\rm second}=0
 \quad\text{in the quotient}.
$$
All cross-block brackets are zero. On the full endomorphisms the cohomology is $\mathfrak{gl}(1\vert1)$. Its supertrace surjects onto the scalars, so passing to traceless matrices leaves $\mathfrak{sl}(1\vert1)$. The class of the original identity maps to the residual identity. Dividing by it leaves just the two odd classes with a nondegenerate alternating pairing. Their bracket is exact. Taking the two displayed representatives as an Abelian subalgebra would fail.

For commuting coordinates $x,y$ on the shifted odd slots,
$$
 (q+xj+yl+xy p)^2=xy(1_{\rm first}+1_{\rm second}).
$$
Thus the graph $xj+yl+xy p$ consists entirely of solutions of the shifted algebraic equation. It has the same induced form since $p$ is orthogonal to $j,l,p$. To straighten it, take the Hamiltonian $xy$ times the linear coordinate pairing with $p$, with sign chosen to translate the complementary slot by $+xy p$. Along the graph starting from $xj+yl$ that pairing stays zero, the two residual coordinates stay fixed and the translation is exactly linear in the flow time. In the resulting coordinates the Hamiltonian has zero derivative on the residual plane. Hence there are no pure residual terms and no terms with just one complementary slot. Apply §2 to the rest. The reduced action is the free Chern–Simons pair of odd generators at the induced pairing. [The matrix replay](ads.log) checks the central square without imposing the quotient first.

## 5. Chiral boundary operators

There is a separate holomorphic observable test. Impose **only** the chiral boundary conditions [HMS (4.1)](https://arxiv.org/pdf/hep-th/9910013#page=17). Take the universal affine vacuum currents of one chiral factor, before (4.2) or a simple quotient. At a boundary a constant gauge parameter that is not required to vanish acts on these currents. Its charge is the zero mode. Write $J^a_m$ for the mode labelled by an element $a$ of the superalgebra and integer $m$. At the matched current level $k$,
$$
 [J^a_m,J^b_n]=J^{[a,b]}_{m+n}
                  +k\,m\,\delta_{m+n,0}\operatorname{STr}(ab).
$$
The level tensor is the boundary symplectic term of (2.14). Varying the bulk gauge constraint produces $(k/2\pi)\oint\operatorname{STr}(\lambda\,\delta\Gamma)$, and its gauge variation gives the cocycle $(k/2\pi)\oint\operatorname{STr}(\lambda\,d\mu)$ with boundary orientation fixed for the chosen chirality. Use the corresponding central extension in the universal module. This specifies the quantum boundary algebra being tested. For the opposite orientation use its own signed form.

The zero mode $J^q_0$ squares to zero and sends $J^a_{-r}$ to $J^{Da}_{-r}$, with no central term. Exact generators pair trivially with closed ones. At each total positive mode weight the Poincaré–Birkhoff–Witt symmetrization of negative modes is an isomorphism of complexes, since $D$ acts by derivations. A paired mode and its partner contract on their graded symmetric algebra by the reverse derivation divided by positive pair count. Thus the cohomology vector space is the graded symmetric algebra of all negative modes of $\mathfrak g_q$. Taking a closed lift in a single current gives a well-defined cohomology class. Its mode bracket is the affine bracket of the quotient at the induced form. The universal current map is onto by symmetrization and injective by the same dimension calculation at every weight. This proves the identification as current algebras including all normally ordered composites. In §4 the simple pole of $j,l$ is exact but the double pole survives. [Boundary replay](boundary.log) gives dimensions $1,2,3,6,9$ through weight four in that case.

For a normalization test, let $d$ and $D_{\rm int}$ be the dimensions of the internal representation and algebra in HMS Table 1. At $t^3=\sigma^3/2$ the form has value $1/2$ on the square. The adjoint supertrace of its square is
$$
 1^2+(-1)^2-d\big((1/2)^2+(-1/2)^2\big)=2-d/2 .
$$
Thus half the Killing form relative to $\operatorname{STr}$ is $2-d/2$ on the simple factor. The same coefficient restricts to the residual algebra. Indeed on closed generators the adjoint product preserves cycles and boundaries, and the two discarded graded traces cancel. The superdimension remains $3+D_{\rm int}-2d$. The Sugawara central charge at noncritical level is consequently
$$
 \frac{k(3+D_{\rm int}-2d)}{k+2-d/2}
$$
on both sides. This is the central charge of the universal affine stress tensor before gravitational boundary reduction. We have not imposed the remaining anti-de Sitter constraints, taken a representation quotient, or determined a global framing prescription.
