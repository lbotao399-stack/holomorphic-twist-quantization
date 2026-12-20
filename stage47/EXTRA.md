# Matching the ABJM quartic with all six supercharges

[Six-charge family](SIX.md) · [General matching](MATCHING.md) · [Trace coefficient](ABJM.md) · [Verification](extra.py) · [Output](extra.log)

Take equal ranks and the parity-invariant formal family of [SIX](SIX.md). A general $\mathcal N=2$ matching would allow independent quartic changes. In this family a second supercharge fixes the tensor. This calculation also gives a constraint on the relative signs of the two levels.

## 1. Restrict a second rigid variation

Keep the commuting ghost of $\bar Q_+$ fixed and vary in an extra spin $-1/2$ direction in the $(\mathbf2,\mathbf2)$ of [SIX §1](SIX.md#1-classical-lift-and-symmetries). The internal metric pairs this direction to the selected determinant line by zero. Thus the mixed translation bilinear is zero. Differentiating the shifted equation once gives a **closed integrated tangent**. The mixed gauge parameter remains in this tangent. Dropping it would lose a term in §2. Transport the tangent with the whole physical action to the matched description.

The generator has $R+\mathrm{gh}=-1$, $J=1/2$, $\Delta_{\rm can}+\mathrm{gh}/2=3$ for its density. The extra charge has $R=0$ and its ghost dimension $-1/2$. Strip that ghost to get the displayed weights. With the count variables of [MATCHING §1](MATCHING.md#1-match-the-invariant-couplings) the equations are
$$
 c+(p+q)/2+2l=x+y-1,\quad
 b+(p+3q)/4+d=x+1/2,\quad
 c/2+b+p/2+q+l+d+(x+y)/2=3 .
$$
Thus $x=y=1$ and the possible contents are
$$
 \boldsymbol\psi^2,\qquad \boldsymbol\phi\,\partial\boldsymbol\phi,\qquad
 \mathbf B\boldsymbol\phi^2 .
$$

Here it is important to obtain a cocycle in these **actual** integrated components. The inclusion of integrated top superfield components with holomorphic derivatives is preserved by the tangent. At positive loop order this follows by the count and common exterior top in [CUTS §2](CUTS.md#2-selection-and-convergence), with any one integrated vertex distinguished. At tree order it follows from the superfield equations. Filter first in loop order, then by field plus shift count and the triangular counts of [MATCHING §1](MATCHING.md#1-match-the-invariant-couplings). In the quotient by these top components the first differential is $-d'$. The top representatives inject in its cohomology, since the polarized calculation leaves precisely the common exterior symbols modulo holomorphic total derivatives. Its other representatives in the required weights would have $x+y<2$, which the equations exclude. Thus the quotient in this degree has zero leading cohomology. Successively subtract full boundaries lifting the leading primitives. This produces the desired representative without an assumption on the absence of operator mixing.

The tangent on the three contents is classical at **every** order in the matched interaction coefficients. With one distinguished vertex and $n+1$ ordinary vertices, at most $2+n+1$ duals are available for $2n+1$ contractions. At $n=2$ equality requires the distinguished $\boldsymbol\psi^2$ and three cubics. There are three more ghosts than gauge duals, but $2+3\cdot3-2\cdot5=1$ output. This is impossible. At odd $n$ the real moment vanishes. There are no other positive-loop cases.

## 2. The three terms and the equations

Use the component whose linear action pairs $A_1,B_1$ with the opposite odd duals. In [Bandres, Lipstein and Schwarz (25)–(30)](https://arxiv.org/pdf/0807.0880#page=8) the corresponding alternating internal tensor has the mixed $1,3$ component on $C^I=(A_1,A_2,B_1^\dagger,B_2^\dagger)$. Its action on $\operatorname{Tr}(A_1 B_2)$ at leading order gives a nonzero multiple of $\operatorname{Tr}(\boldsymbol\psi_{B_1}B_2)$. This is a nonzero class at the quadratic field order. It survives the free matter resolution, and the derivative-free tree differential of an odd matter letter begins with three scalars. The off-diagonal flavour current is closed by the cyclic quartic. This detects the nonzero leading coefficient even modulo an exact change of generator.

Write $\alpha,\beta$ for the coefficients of the two quadratic terms, with $\alpha$ invertible as a formal series. The opposite flavour weights of a matter field and its dual require the complementary $A_2,B_2$ in the second term. Up to a divergence the most general representative is
$$
 G=\alpha\operatorname{Tr}(\boldsymbol\psi_{A_1}\boldsymbol\psi_{B_1})
    +\beta\operatorname{Tr}(A_2\partial B_2)
    +\mathbf B_A u^A(A_2,B_2).
$$
Here $u^A$ is an equivariant bilinear with values in the two gauge algebras. The separate central charges forbid two arrows in the same direction. Under the two independent flavour rotations the component with the indicated weights is unique for each quadratic term. The gauge term allows central traces too. No value of $\alpha$ needs to be chosen.

Use matrices in the two fundamental spaces for the gauge ghost and let $Z_L,Z_R$ be independent test matrices for its holomorphic derivative. The variation of the term with $\beta$ has derivative part
$$
 \beta\big(\operatorname{Tr}(Z_R B_2 A_2)-\operatorname{Tr}(Z_L A_2 B_2)\big).
$$
The gauge-dual variation cancels it if and only if
$$
 \mathsf k(u,Z)=\beta\big(\operatorname{Tr}(Z_L A_2B_2)
                                  -\operatorname{Tr}(Z_R B_2A_2)\big).
$$
There is no unvaried-ghost term left, by gauge invariance. A coefficient of $\partial\mathbf c$ without any other derivatives integrates to zero for every test only if its field polynomial is constant. Here it is quadratic. The other terms in the variation are
$$
 \alpha\operatorname{Tr}\!\left(
    -(\partial_{A_1}W)\boldsymbol\psi_{B_1}
        +\boldsymbol\psi_{A_1}(\partial_{B_1}W)\right)
 -\mu_A u^A .
$$
$\mu_A=\boldsymbol\psi_i\rho_A{}^i{}_j\boldsymbol\phi^j$ as before. The two terms with the second pair of odd fields force
$$
 u_L A_2=A_2 u_R,\qquad u_R B_2=B_2u_L .
$$
The other two equations are
$$
 \alpha\,\partial_{B_1}W=u_L A_1-A_1u_R,\qquad
 -\alpha\,\partial_{A_1}W=u_R B_1-B_1u_L .
$$

## 3. Solving the level and potential constraints

For $N\ge2$ let $\kappa_L,\kappa_R$ be the coefficients of the fundamental traces on the traceless summands of the actual transported level form, in the elementary matrix basis of [ABJM §3](ABJM.md#3-a-physical-matter-coefficient). Invariance pairs neither simple summand with the centre or the other summand. Solving the derivative equation gives
$$
\begin{aligned}
 u_L&=\frac{\beta}{\kappa_L} A_2B_2+
              d_L \operatorname{Tr}(A_2B_2)1,\\
 u_R&=-\frac{\beta}{\kappa_R} B_2A_2+
              d_R \operatorname{Tr}(A_2B_2)1 .
\end{aligned}
$$
The scalars $d_L,d_R$ include the traceless subtractions. At tree level $W$ in [PHYSICAL](PHYSICAL.md) has nonzero derivative and $\alpha$ is nonzero. Hence $\beta$ is a unit too. Set $A_2=1$ and take $B_2$ first nonzero traceless and then the identity. The second-pair equations give
$$
 \kappa_R=-\kappa_L,\qquad d_R=d_L .
$$
The common central shift acts trivially on both arrows. Therefore the last two equations integrate to
$$
 W=\frac{\beta}{\alpha\kappa_L}
       \operatorname{Tr}(A_1B_1A_2B_2-A_1B_2A_2B_1).
$$
An integration constant independent of $A_1,B_1$ would violate the two flavour weights of the invariant quartic. In particular an independent coefficient of
$$
 \operatorname{Tr}(A_1B_1)\operatorname{Tr}(A_2B_2)
  -\operatorname{Tr}(A_1B_2)\operatorname{Tr}(A_2B_1)
$$
is excluded. The tree values $\kappa_L=-k/(2\pi)$ and $W$ of (2.5) give $\beta/\alpha=-2$. [The component test](extra.log) gives zero after summing the three variations through rank four. At ranks two through four the added double trace gives respectively 48, 288 and 960 nonzero monomials, with variation independent of that of the single trace. At rank one both potentials vanish and the first-pair equations reduce to the Abelian charge constraint.

## 4. Fixing the formal representative

The equal-rank parity can be combined with an internal permutation of the two flavour planes and a spin-frame choice so that it preserves the selected charge. Explicitly it reverses $t$, interchanges the two gauge factors and $A_i\leftrightarrow B_i$. On the bottom duals it acts by $\boldsymbol\psi_{A_i}\leftrightarrow-\boldsymbol\psi_{B_i}$ and $\mathbf B_L\leftrightarrow-\mathbf B_R$ using the two copies of the dual gauge algebra. The bottom ghosts exchange. The chiral quartic changes sign by cycling the four matrices. In [PHYSICAL §2](PHYSICAL.md#2-a-local-coordinate-change) $A_t,\sigma,\psi_-,\bar\lambda_+,F$ have a minus on exchange, $A_z,A_{\bar z},\psi_+,\bar\lambda_-$ a plus. The displayed transformation and the removed pairs therefore commute with this operation. The top extraction contributes the time sign. The kinetic form, interaction and the codifferential are preserved. Equivalently the alternating spinor matrix acts with eigenvalues $1,-1$ on the two spin slots and the internal permutation exchanges the two determinants back after the duality in [SIX §3](SIX.md#3-the-parity-test). All linear subtractions and primitives in the comparison can be averaged with this involution and the two flavour groups. The transformed level then changes sign on exchange, so its symmetric central matrix in the two identity directions has opposite diagonal entries and no mixed entry.

Within perturbation theory the simple and central level coefficients can both be matched while preserving the six-charge identities. Vary the full classical family with $k$ for the first coefficient. For the second, the diagonal Abelian connection appears only linearly paired to the relative connection in the Chern–Simons term, as in [Bandres, Lipstein and Schwarz (11)–(12)](https://arxiv.org/pdf/0807.0880#page=5). The matter representation annihilates it. Pull back the whole classical family by a scalar on the diagonal connection, its ghost and that component of $w$, with reciprocal on the duals. This commutes with the rigid actions after transport, preserves the shift equation and varies just the central level. In the $\mathcal N=2$ lift use the same operation on the entire diagonal multiplet. At a fixed positive loop order these two derivatives give an invertible triangular map to the two coefficients. Add them with the required coefficients and apply [SIX §3](SIX.md#3-the-parity-test) to extend one order further. At rank one only the central change is needed.

Finally, for the nonzero single-trace coefficient just obtained, use the simultaneous source change on the four chiral superfields and the reciprocal on their four duals. In the pullback of the density a scalar factor on the chiral arguments raises the quartic coefficient by its fourth power and leaves both the gauge action and level unchanged. Use the fourth root with constant term one of the ratio of the target coefficient $4\pi/k$ to the transported one. This fixes the matched fields of [ABJM](ABJM.md). It changes no tree normalization. Reverse this step for a fixed input scheme. In particular this proof does not identify the bare coefficient of an independently chosen compact regulator or allow continuous changes of an integral charge lattice.
