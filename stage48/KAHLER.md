# An exact interacting four-dimensional test beyond power counting

[The global comparison](#3-what-the-holomorphic-integral-computes) · [Physical integration](#4-the-physical-integral-at-every-spectral-cutoff) · [Residues](#5-evaluate-the-integral-including-ramification) · [Exact tests](residue.py) · [Flux sectors](MAXWELL.md)

## 1. A statement with a specified regulator and observables

Take a connected compact spin Kähler surface $M$ with $H^{0,1}(M)=H^{0,2}(M)=0$, for example $\mathbb P^1\times\mathbb P^1$. Use [Closset, Dumitrescu, Festuccia and Komargodski (CDFK), (3.6)–(3.7)](https://arxiv.org/pdf/1407.2598#page=17) with $U=V=0$, R line $K^{-1/2}$ for the canonical bundle $K$, and their one scalar supercharge $\delta$. Use the physical kinetic terms (2.27), chiral and anti-chiral integrals (2.25)–(2.26), with trivial gauge group.

Take $N$ chiral fields $X^I$ of R charge zero and $N$ chiral fields $Y^I$ of R charge two. The species label $I$ in each space takes values $1,\ldots,N$. Use the physical Hermitian kinetic form to pair each space with its conjugate, written in dual slots. We take
$$
 W=Y^I f_I(X),\qquad \widetilde W=\widetilde Y_I\widetilde f^I(\widetilde X)
$$
with conjugate polynomials on the unitary contour. Assume all $f_I$ have degree $d\ge1$ and their leading homogeneous terms have no common nonzero zero. For $d\ge3$ the highest superpotential coupling has dimension $2-d<0$. The fermion R charges are $-1,+1$ per pair, with both the first and third traces zero.

Use the finite spectral integral of §2. Let $P$ be a polynomial in $\widetilde X$ obtained by multiplying arbitrary polynomial insertions at finitely many points, also allowing coincidences. The insertion on the left below means the original list at its given positions. The denominator is a single insertion of the Jacobian determinant, with the same ordered species bases as in the numerator. Both brackets are unnormalized integrals. At **every** such cutoff and every real $\hbar>0$,
$$
 \boxed{\displaystyle
 \frac{\big\langle P(\widetilde X)\big\rangle}
      {\big\langle \det(\partial\widetilde f/\partial\widetilde X)\big\rangle}
 =
 \frac{1}{d^N}
 \left.\sum_{\substack{\widetilde f(x)=w\\\mathrm{regular\ fibre}}}
 \frac{P(x)}{\det(\partial\widetilde f/\partial x)}
 \right|_{w=0}^{\rm holomorphic\ extension}.}
$$
The coordinates $x_I$ are the constant values of $\widetilde X_I$, and $w^I$ are values of $\widetilde f^I$. The extension at a critical value is proved in §5. The denominator is nonzero even when the vacuum integral vanishes. The same expression comes from the holomorphic cotangent theory with its induced cycle. In particular the cutoff limit exists for these ratios. This is a statement about specified protected correlators. Construction of all continuum correlation functions of an irrelevant interaction is outside this result.

## 2. The finite physical complex

The physical component change is [CDFK (3.16)–(3.19)](https://arxiv.org/pdf/1407.2598#page=20). For a multiplet of R charge $r$ the independent anti-chiral variables are the zero-, one- and two-form components $\widetilde{\mathcal C},\widetilde{\mathcal X}_{\bar i},\widetilde{\mathcal M}_{\bar i\bar j}$ in the antiholomorphic complex with values in $K^{r/2}$. In particular $\widetilde{\mathcal C}=p^{r/2}\widetilde\phi$, with $p$ the spinor bilinear in CDFK (3.3). The supercharge acts by
$$
 \delta\widetilde{\mathcal C}=0,\qquad
 \delta\widetilde{\mathcal X}_{\bar i}=2i\partial_{\bar i}\widetilde{\mathcal C},\qquad
 \delta\widetilde{\mathcal M}_{\bar i\bar j}
 =-4(\partial_{\bar i}\widetilde{\mathcal X}_{\bar j}
      -\partial_{\bar j}\widetilde{\mathcal X}_{\bar i}).
$$
The right sides are written in holomorphic line frames. The chiral slots satisfy
$$
 \delta\mathcal C=\mathcal X,\quad\delta\mathcal X=0,\qquad
 \delta\mathcal X_{ij}=\mathcal M_{ij},\quad\delta\mathcal M_{ij}=0.
$$
Their line factor is $K^{-r/2}$. Parity is odd on the $\mathcal X$ slots and even on the others. The anti-chiral R charges at form degrees $0,1,2$ are $-r,1-r,2-r$, respectively. The chiral charges are $r,r-1,r-1,r-2$ in the displayed order. Thus $\delta$ lowers R charge by one. The chiral and anti-chiral top auxiliary slots here are fixed by the two equations for $\mathcal M,\widetilde{\mathcal M}$ in CDFK. In particular the physical auxiliary product in (2.27) is $-\widetilde F F$.

Use all eigenmodes of the Dolbeault Laplacian up to a common bound on each anti-chiral complex, with all zero modes. Use the dual spaces to degrees zero and two on $\mathcal C,\mathcal X$ and $\mathcal X_{ij},\mathcal M_{ij}$ respectively, via the metric and integration in (3.28). Restrict the original action to these fields. Evaluate products of fields **before** any final pairing. No repeated truncation of nonlinear products is made. This finite subspace is invariant because the differential is linear and $\bar\partial$ commutes with the Laplacian. The change in fermionic and bosonic measure under $\delta$ is zero by the triangular arrows. The Ward calculation needs no infinite product of Jacobians.

Let $n_0,n_1,n_2$ be the total dimensions of the three retained mode spaces, counting both matter species. Serre duality and the two vanishing assumptions give
$$
\begin{array}{c|ccc}
 & h^0 & h^1 & h^2\\ \hline
 \mathcal O&1&0&0\\
 K&0&0&1
\end{array}
 \qquad n_1=n_0+n_2-2N.
$$
Here $h^j$ is the dimension of Dolbeault cohomology in degree $j$. The dimension identity holds at every cutoff because the positive spectrum is exact. In the physical kinetic term the scalar form is $2\|\bar\partial\widetilde{\mathcal C}\|^2$ with the conjugate metric of (3.28). On the fermions the two derivative blocks there pair degree one against the exact image from degree zero and the coexact image from degree two. Their joint matrix is invertible between the positive chiral slots and all anti-chiral degree-one slots, by the orthogonal Hodge decomposition. The two types of unused chiral fermion are the harmonic $\mathcal X$ of $X$ and $\mathcal X_{ij}$ of $Y$. The first is constant. The second is a constant multiple of the canonical identity in $K\otimes K^{-1}$, as is its auxiliary partner. This last fact is also immediate from (3.16) with $r=2$.

## 3. What the holomorphic integral computes

In the Batalin–Vilkovisky complex lift the component change by its inverse cotangent map. By [CDFK (3.24), (3.29)](https://arxiv.org/pdf/1407.2598#page=22) the chiral interaction and kinetic terms are $\delta$ of the integrals of
$$
 \frac{i}{16}\sqrt g\,\mathcal X_{ij}(W)
 dz^i\wedge dz^j\wedge d\bar z^{\bar1}\wedge d\bar z^{\bar2},
 \qquad
 \left(-i\widetilde{\mathcal X}^{\,i}\nabla_i^c\mathcal C
       -\tfrac18\widetilde{\mathcal M}_{\bar i\bar j}
                     \mathcal X^{\bar i\bar j}\right)\sqrt g\,d^4x,
$$
respectively. The superscript $c$ denotes the Chern connection. The metric raises the two holomorphic indices in the last contraction. Translate the antifields by the derivatives of these primitives to remove their variations. The second bracket is zero and the translation has unit Berezinian because both generators are field-only. The chiral pairs contract together with their dual arrows. Insertions of $\widetilde X$ are fixed by the shear.

The surviving interaction is the anti-chiral integral, a function only of the base variables of the antiholomorphic cotangent theory. It is closed by (3.25)–(3.26). It has zero self-bracket and zero BV Laplacian. Its products are the ordinary anti-chiral multiplet products (A.2). For example in a product of two multiplets the extra top term is
$$
 2i(\widetilde{\mathcal X}_{1,\bar i}\widetilde{\mathcal X}_{2,\bar j}
       -\widetilde{\mathcal X}_{1,\bar j}\widetilde{\mathcal X}_{2,\bar i}).
$$
The free Dolbeault homotopy is the adjoint divided by the Laplacian on positive modes. Its propagator pairs a base and a cotangent slot. There is no contraction between any two vertices, or with the indicated base insertions. Hence the exact pushforward to harmonic modes is their restriction multiplied by a field-independent Gaussian. Algebraically one can also contract the positive base and dual pairs at finite cutoff. The difference between a closed base functional and its harmonic restriction is $\delta$ of the base homotopy applied to that difference. Its shear has no higher brackets. Both arguments leave the same residual integral.

Write $y_I$ for the physical constant $\widetilde F$ of $Y$ and $\mathrm{Vol}(M)$ for the Riemannian volume. The harmonic action from (2.26) is
$$
 S=\mathrm{Vol}(M)\,y_I\widetilde f^I(x).
$$
There is no harmonic degree-one field. Use the middle-dimensional cycle $y_I=f_I(\bar x)$ dictated by the physical auxiliary equation in §4. In ordered bases, pulling the holomorphic volume element back to this graph gives the determinant of $\partial f/\partial\bar x$ times the real volume form, up to a nonzero constant common to every insertion. Equivalently the pullback is the exterior product of the $dx_I$ with the $d(f_I(\bar x))$ in their original order. The cycle is convergent by the leading homogeneous hypothesis. A ramification point can make the pulled-back form zero without invalidating the graph. The physical calculation below checks this cycle and the determinant, which the differential alone would not fix.

With even harmonic variables and odd antifields use [Paper I bracket](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L73-L78) for the BV bracket and Laplacian. For example
$$
 (\{S,-\}-\hbar\Delta)(P(x)y^{\ddagger I})
   =-\mathrm{Vol}(M) P(x)\widetilde f^I(x).
$$
For simple roots the stationary equations are $\widetilde f=0$ and $y_I\partial\widetilde f^I/\partial x_J=0$, hence $y=0$. The full sequence is regular, since the quotient is zero-dimensional in a polynomial ring on $2N$ variables. The classical Koszul complex has no other cohomology. The loop perturbation preserves representatives in $x$ alone, because the Laplacian kills them, and adds no differential on this degree-zero cohomology. For multiple roots only the displayed identity and the correlation formula are asserted. For instance at $N=1,\ \widetilde f=x^d$ one has
$$
 (\{S,-\}-\hbar\Delta)(x x^\ddagger-dy y^\ddagger)=\hbar(1-d).
$$
The cancellation of the two classical terms is exact. This global quantum divergence prevents inferring a free residual cohomology module from a local chiral-ring calculation.

## 4. The physical integral at every spectral cutoff

Let $t$ be real and positive. Multiply **both** the physical kinetic action and the chiral integral by $t$. Leave the anti-chiral integral unchanged. Their derivative in $t$ is the variation of §3. To justify the Ward identity including the boundary of field space, integrate the auxiliary slots first. Write $W'$ for the derivative in all physical scalars and $\Pi$ for the projection onto the duals of the retained auxiliary modes. In orthonormal modes the auxiliary terms are
$$
 -t\widetilde F_I F^I+t F^I(\Pi W')_I+
       \widetilde F_I(\Pi\widetilde W')^I .
$$
Here $I$ temporarily runs through the paired auxiliary modes. Translating $F$ by $\Pi\widetilde W'/t$ and $\widetilde F$ by $\Pi W'$ completes the square. The remaining scalar potential is $\|\Pi W'\|^2$, independent of $t$. On a translated convergent Gaussian plane the centered variables satisfy $\widetilde F=-F^\dagger$. The Gaussian factor scales as $t^{-n_2}$. For each scalar value this translation is also obtained by ordinary complex Gaussian integration with linear sources. The integrand is entire in the auxiliary coordinates. Polynomial insertions give the differentiated Gaussian. Fibre integration by parts and parameter differentiation are valid with the same moments. In particular the equation on the opposite auxiliary is $\widetilde F=\Pi W'$ with no factor of $t$ on the right.

Denote by $z^I$ the constant physical $X^I$ and by $u$ the remaining scalar coefficients after rescaling them by $t^{1/2}$. The remaining scalar integral has exponential
$$
 \exp\left[-\frac{1}{\hbar}
 \left(2\|\bar\partial u\|^2+
              \|\Pi W'(z+t^{-1/2}u)\|^2\right)\right].
$$
The argument of the norm includes both species, and $z$ has zero $Y$ component. To see the decay, fix the finite cutoff. All its norms are equivalent, and $\|\bar\partial u\|$ bounds $\|u\|$ from below by a positive multiple. The constant $Y$ auxiliary tests exactly the average of $f(X)$. The leading vector of $f$ has a strictly positive minimum norm on the unit sphere. For $|z|$ sufficiently large and $\|u\|\le c|z|$ with sufficiently small $c>0$, the average has norm at least a fixed positive multiple of $|z|^d$, uniformly for $t\ge1$. Indeed the change of every leading monomial divided by $|z|^d$ is bounded by a polynomial in $c$ with zero constant term. Every lower monomial divided by $|z|^d$ tends uniformly to zero there. In the complementary region the kinetic term bounds both $\|u\|^2$ and $|z|^2$. Therefore every polynomial moment has an integrable majorant, with Gaussian decay in $(z,u)$ for large norm. The same proof is uniform on compact positive $t$ intervals. No estimate uniform in the spectral cutoff is required.

For the Ward identity use the primitives of §3 times the insertions and the exponential. Their total variation integrates to zero. Odd derivatives are Berezin boundaries. Auxiliary derivatives integrate to zero by the fibre identity. A scalar derivative can be moved through the auxiliary Gaussian moments, after which its boundary is zero by the decay just proved. The measure divergence is zero by §2. Since $\delta\widetilde X=0$, this gives the exact identity
$$
 \frac d{dt}\langle P\rangle_t=0 .
$$
All manipulations apply to a polynomial at coincident points too.

It remains to take the large-$t$ limit at this **fixed** cutoff. A term with $j$ anti-chiral Yukawa bilinears uses $n_1-2j$ kinetic bilinears to saturate the anti-chiral fermions. Saturating the other $n_0+n_2$ fermions then needs $N+j$ chiral Yukawa bilinears. The scalar rescaling, auxiliary determinant and two factors of $t$ in the action give the net power
$$
 -(n_0-N)-n_2+(n_1-2j)+(N+j)=-j .
$$
Thus only $j=0$ survives. The bound above permits taking this limit under the remaining integrals. The kinetic determinant consumes exactly the nonharmonic chiral slots. On the $2N$ unused fermions the chiral Yukawa term is the pairing of the constant $\mathcal X$ of $X$ with the constant $\mathcal X_{ij}$ of $Y$ through $\partial f_I/\partial z^J$. In (A.2) the two possible terms are $\mathcal X_1\mathcal X_{2,ij}-\mathcal X_{1,ij}\mathcal X_2$. On the harmonic slots only one ordering contributes to the product, and interchanging the multiplets gives the same expression by odd anticommutation. Hence the fermionic integral is a nonzero insertion-independent factor times **one** determinant, without a conjugate determinant. The nonzero factor is the kinetic determinant, the constant top-component pairing of (3.23), the auxiliary Gaussian and the positive scalar Gaussian. At zero nonconstant scalar modes $\Pi W'$ has only the constant $Y$-dual component $f(z)$.

Consequently ratios of these physical integrals are ratios of
$$
 \int_{\mathbb C^N}d^{2N}z\
    \det\!\left(\frac{\partial f}{\partial z}\right)
    P(\bar z)\exp\left[-\frac{\mathrm{Vol}(M)}{\hbar}\|f(z)\|^2\right].
$$
This is precisely the integral of §3 with $x=\bar z$ and $y=f(z)$. The two calculations agree before evaluating any residues. In particular the cutoff-dependent determinants cancel from ratios, with no hypothesis that each absolute Gaussian defines a regulator-independent number.

## 5. Evaluate the integral including ramification

The leading hypothesis gives $|f(z)|\ge c|z|^d$ for large $|z|$ with $c>0$, so the map is proper. Each fibre is a compact affine algebraic set and hence finite. Homogenizing its equations gives $N$ degree-$d$ hypersurfaces in projective $N$-space with no common point at infinity. Bézout gives $d^N$ points with multiplicity. The same holds for $\widetilde f$.

On a regular fibre write
$$
 R(w)=\sum_{\substack{\widetilde f(x)=w\\\mathrm{inverse\ branches}}}
             \frac{P(x)}{\det(\partial\widetilde f/\partial x)} .
$$
The real Jacobian is the squared modulus of the complex determinant. The change of variables therefore gives the integral of $R(w)$ against the radial Gaussian in $w$. The branch locus has measure zero. Local integrability of $R$ follows by bounding its absolute integral on a compact set by the integral of $|P(x)\det(\partial\widetilde f/\partial x)|$ on the compact preimage.

Here is a distributional check across the branch locus. Write $J^{IJ}=\partial\widetilde f^I/\partial x_J$, and let $(\operatorname{adj}J)_{JI}$ be the adjugate, so $J^{IJ}(\operatorname{adj}J)_{JL}=\delta^I{}_L\det J$. For a compactly supported smooth test $\varphi$,
$$
\begin{aligned}
 \int R(w)\,\partial_{\bar w^I}\varphi(w)\,d^{2N}w
 &=\int P(x)\,\overline{\det J(x)}\,
            (\partial_{\bar w^I}\varphi)(\widetilde f(x))\,d^{2N}x\\
 &=\int P(x)\,\overline{(\operatorname{adj}J)_{JI}}\,
             \partial_{\bar x_J}(\varphi\circ\widetilde f)(x)\,d^{2N}x=0 .
\end{aligned}
$$
In the last step the derivative of a cofactor contracts a symmetric second derivative with the two alternating column slots in its determinant. For $N=1$ the cofactor is constant. This proves $\bar\partial R=0$ distributionally, hence $R$ extends holomorphically. The Gaussian integral of the extended function is
$$
 \left(\frac{\pi\hbar}{\mathrm{Vol}(M)}\right)^N R(0).
$$
Indeed the spherical mean is its central value and absolute integrability follows from the original polynomial integral. For $P=\det J$ each regular summand is one. This gives the nonzero denominator and the factor $d^{-N}$ of §1, also for a critical fibre at zero.

For one pair take $\widetilde f(x)=m x+\lambda x^4$, $\lambda\ne0$, using $m,\lambda$ for the anti-chiral coefficients. For $m\ne0$ the derivative at zero is $m$ and at the other three roots is $-3m$. Hence the sums for $P=1,x^3,x^6$ are respectively
$$
 \frac1m-\frac3{3m}=0,\qquad
 \frac1{\lambda},\qquad -\frac m{\lambda^2}.
$$
Dividing by the sum for $\widetilde f'$ gives $0,1/(4\lambda),-m/(4\lambda^2)$. At $m=0$ the four inverse branches at $w\ne0$ have $x^4=w/\lambda$. Their sum gives the same limits. The physical partition integral without an insertion is zero here. Replacing the denominator of §1 by that partition integral would be undefined.

## 6. Local BMHV statement

The exact finite-mode integral fixes a protected sector including its cycle. Ordinary perturbative dimensional regularization alone does not prescribe a sum over isolated vacua. On a chart the physical prescription is [Stage 42 §1](../stage42/eft/REDUCTION.md#1-classical-charges-and-the-regulator), with the polynomial signs read in the physical auxiliary convention of CDFK (2.25)–(2.27). In transporting a vertex use the actual auxiliary coefficient. In particular it is $+F^I\partial_I W$ here and $-F^I\partial_I W$ in [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex#L25-L34). Identifying those two polynomials with the same sign at fixed auxiliary would change the action.

After the shear the interaction and all these sources are base-only. Every internal line needs a dual endpoint. Thus there are no connected local corrections with an internal line, including a marked hatted line, for this sector in the retained prescription. For other local columns, in a curved chart use a metric frame, expand in jets of the connection and metric about the centre of a collapsing cluster and continue the leading denominators and physical spinor blocks in $4-2\epsilon$ dimensions. The lift and action defects must be subtracted as in [Stage 43 §§1–3](../stage43/SOURCES.md). A finite source change to the reduced prescription uses the local diagonal differences with the transported free Gaussian. On a compact surface the harmonic projector is smooth and is kept on both sides. In a heat description the comparator uses the common positive-mode Green kernel with the same harmonic subtraction. No fractional-dimensional continuation of the compact manifold or its flux lattice enters. The equality of the **nonperturbative** ratios is proved by §§2–5 with a spectral cutoff. It does not follow from the absence of diagrams in a formal expansion around a single root.
