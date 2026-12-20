# A compact quantum comparison on circle bundles

[Dualization and magnetic composites](COMPACT.md) · [Exact sums](finite.py) · [Component calculation](curved.py)

## 1. One supercharge on the physical fields

Take $M_{g,p}\to\Sigma_g$ of circle degree $p$ and odd base genus $g$. Use the rigid background, periodic fibre spinors and frame $\eta,e^1,e^{\bar 1}$ of [CKW (3.3)–(3.18)](https://arxiv.org/pdf/1701.03171#page=24) in the A-twist gauge. Here $\eta=\beta(d\psi+C)$, $\psi$ has period $2\pi$ and $\beta$ is the fibre radius. The canonical bundle $K$ on $\Sigma_g$ has degree $2g-2$. Choose a fourth root compatible with the square root giving the R line, and use its pullback. It exists since $(g-1)/2$ is integral and multiplication by four on the degree-zero Jacobian is onto. This realizes (3.18) for $r=1/2$. Use just $\widetilde\delta$ of the two scalar supersymmetries, the one annihilating the chiral scalar. It becomes the chiral-letter choice of [Stage 47](../stage47/PHYSICAL.md#2-a-local-coordinate-change) in a flat frame.

After [compact integration](COMPACT.md#1-integrate-the-whole-diagonal-multiplet) the gauge part of the covariant derivative is flat. Consider one chiral of charge $q=\pm1$. In the component notation of [CKW (3.55)–(3.60)](https://arxiv.org/pdf/1701.03171#page=33), $\mathcal A,\mathcal B$ take values in $K^{1/4}\otimes L_h^q$ and $\mathcal C,\mathcal F$ have an additional antiholomorphic frame index. The tilde fields are in the dual bundles, using the metric on the unitary frame. Write $D_0,D_{\bar 1}$ for the vertical and antiholomorphic derivatives of (3.59). They commute on these slots because the nonflat connection and the frame are pulled back. At zero background mass,
$$
\begin{aligned}
 \widetilde\delta\mathcal A&=0,&
 \widetilde\delta\mathcal B&=-2iD_0\mathcal A,&
 \widetilde\delta\mathcal C&=2iD_{\bar 1}\mathcal A,&
 \widetilde\delta\mathcal F&=-2iD_0\mathcal C-2iD_{\bar 1}\mathcal B,\\
 \widetilde\delta\widetilde{\mathcal A}&=\widetilde{\mathcal B},&
 \widetilde\delta\widetilde{\mathcal B}&=0,&
 \widetilde\delta\widetilde{\mathcal C}&=\widetilde{\mathcal F},&
 \widetilde\delta\widetilde{\mathcal F}&=0 .
\end{aligned}
$$
Indeed $\widetilde\delta^2\mathcal F=4[D_0,D_{\bar 1}]\mathcal A$. With the frame forms on the left, this is $-d'$ on
$$
 \mathcal A+\eta\,\frac{\mathcal B}{-2i}
 +e^{\bar 1}\frac{\mathcal C}{2i}
 +\eta e^{\bar 1}\frac{\mathcal F}{4},
 \qquad d'=\eta D_0+e^{\bar 1}D_{\bar 1}.
$$
Forms are taken modulo $e^1$. In particular $d\eta$ is horizontal of type $(1,1)$ so it drops out. The frame expression means the covariant exterior differential in this quotient. The residual spin of the dual bottom slot is $1-r/2=3/4$. It takes values in $K^{3/4}\otimes L_h^{-q}$. The powers of $K$ add to one, as required by integration.

On the actual physical kinetic term [CKW (3.67)](https://arxiv.org/pdf/1701.03171#page=35) the following equality holds **before** integrating over the fields,
$$
\begin{aligned}
 &\widetilde\delta\left(
 -\mathcal F\widetilde{\mathcal C}
 -\tfrac i2\widetilde{\mathcal A}D_0\mathcal B
 +2i\widetilde{\mathcal A}D_1\mathcal C\right)\\
 &\quad=\widetilde{\mathcal A}(-D_0^2-4D_1 D_{\bar 1})\mathcal A
 -\mathcal F\widetilde{\mathcal F}
 -\tfrac i2\widetilde{\mathcal B}D_0\mathcal B
 -2i\widetilde{\mathcal C}D_0\mathcal C
 +2i\widetilde{\mathcal B}D_1\mathcal C
 -2i\widetilde{\mathcal C}D_{\bar 1}\mathcal B .
\end{aligned}
$$
The two signs with $\widetilde{\mathcal C}$ on the left come from moving it through an odd variation. The antifield translation by this primitive is global, including in a nontrivial flat line. For example its left derivative in $\mathcal F$ is $-\widetilde{\mathcal C}$. The two tilde pairs and their cotangents then contract. The remaining theory is the cotangent complex of $d'$ with the indicated dual bundle. This is a complex of fields including sources. Dropping an exact physical density inside a possibly divergent ordinary integral would give no such justification.

## 2. Mode comparison with all zero modes retained

Take the character $x=e^{2\pi i u}=e^{-i\oint A_b}$ on the fibre. A flat finite connection has $ku\in\mathbb Z$, and
$$
 m=pu\in\mathbb Z,\qquad (u,m)\longmapsto(u+1,m+p)
$$
is a change of lift. For $p=0$ take $m=0$. The $2g$ base holonomies are independent. The mode $e^{in\psi}$ has $D_0=i(n+qu)/\beta$. On the base its line is
$$
 K^{1/4}\otimes{\cal O}(pn+qm)
$$
with the degree-zero flat factors understood. Here $\mathcal O(d)$ denotes a line of degree $d$ with the holomorphic structure of the mode, as in [CKW (4.37)–(4.40)](https://arxiv.org/pdf/1701.03171#page=42). On nonzero $D_0$ the contraction of $d'$ is $\iota_{\partial_\psi/\beta}/D_0$. At $D_0=0$ use the Dolbeault adjoint divided by its Laplacian on positive modes, and keep $H^0,H^1$ and their $\eta$ copies. On the dual side this gives their Serre duals with complementary exterior degree.

For the physical Gaussian choose a nonzero singular value $s$ of $D_{\bar 1}$ so its two paired derivative entries in orthonormal frames are $s,-s$. Write $D_0=i\omega$ on these modes. From the four spinor terms of §1 the determinant is
$$
 \det\begin{pmatrix}
  \omega/2&-2is\\
  -2is&2\omega
 \end{pmatrix}
 =\omega^2+4s^2 .
$$
This cancels precisely the eigenvalue of the complex scalar. The algebraic auxiliary integral is constant. On the kernel of $D_{\bar 1}$ the ratio has one inverse vertical eigenvalue and on its cokernel one vertical eigenvalue, with field-independent Gaussian constants as in CKW (4.36). The same answer comes from the reduced cotangent theory. Contract a nonzero horizontal pair, whose even and odd copies have equal vertical eigenvalue. On horizontal cohomology the remaining two-term maps are $D_0$ on $H^0$ and $D_0$ with reversed parity on $H^1$. Riemann–Roch gives
$$
 \dim H^0-\dim H^1=pn+qm-\frac{g-1}{2}.
$$
A zero vertical eigenvalue on these spaces is left out of the determinant and its coordinates are kept. The complex varies with the flat base line even when this difference does not. This is why the unrefined index alone cannot give the operator comparison.

For insertions one can work at any finite cutoff on these paired modes. Add linear test sources, perform the component change of §1 and its inverse transpose on the dual sources, translate by the displayed primitive, and contract the two removed pairs. Equivalently on any polynomial use the physical Wick exponential on positive modes, then the projection to the retained complex and harmonic slots. To pass from one normal product to another compose with the inverse of the target Wick exponential. On a contracted pair the supercommutator with the kinetic differential is the identity minus the harmonic projection, which is the chain identity for these contractions. At finite cutoff this follows by multiplying the two-by-two matrix above by its adjugate and reversing the algebraic pairs. Products use the same exponential on the product of sources. Intertwining is also seen by conjugating the free differential by each Wick exponential. In the free theory this fixes every polynomial moment of the nonzero modes. Separated kernels have the elliptic Green limit. At coincident points subtract the same local parametrix before taking the finite part, or use the local change in §5. Finally apply the finite average of [COMPACT §2](COMPACT.md#2-which-flat-sectors-have-a-sign). These operations preserve the zero-mode complex, including its kernel and cokernel for every $h$.

## 3. The finite contact term

Use the gauge-invariant chiral determinant of [CKW (4.46)–(4.51)](https://arxiv.org/pdf/1701.03171#page=44). It is fixed by decoupling a large positive mass. In these conventions each complex spinor of charge $q$ has gauge contact level $-q^2/2$ at zero mass, see (2.24)–(2.27). Thus the four chiral determinants have total $-2$ for $A_b$. Their mixed gauge-R term vanishes since the charges sum to zero. To implement the opposite **physical** gauge levels of [COMPACT](COMPACT.md), add level $+2$ for $A_b$ in this prescription. The integer matrix on $(A_b,A_{(2)})$ in the integral is then
$$
 \begin{pmatrix} k+2&k\\ k&0\end{pmatrix}.
$$
The mixed constraint is unchanged. The extra weight on a flat line is $e^{2\pi i m^2/p}$ for $p\ne0$, or one on the product. We leave the pure background phases of the four CKW determinants as supplied, with no further pure R or gravitational Chern–Simons terms. An absolute phase below refers to this prescription.

For a charge-one chiral at $(u,m)$ the mode result is
$$
 \mathcal F^\Phi(u)^p\Pi^\Phi(u)^{m-(g-1)/2},\qquad
 \Pi^\Phi(u)=\frac1{1-x},\qquad
 \mathcal F^\Phi(u)=
 \exp\left(\frac{\operatorname{Li}_2(x)}{2\pi i}+u\log(1-x)\right).
$$
Here $\Pi^\Phi,\mathcal F^\Phi$ are respectively the regulated product of $(n+u)^{-1}$ and of $(n+u)^{-n}$. Their origins follow by separating the $pn$ term of the index in §2. For a check of the regularization put $\operatorname{Im} u>0$. The logarithmic derivative of $\Pi^\Phi$ is $-\pi\cot(\pi u)-i\pi$ by symmetric partial fractions and the subtraction at $+i\infty$. The logarithmic derivative of $\mathcal F^\Phi$ is its negative times $u$, by writing $n=(n+u)-u$ and subtracting the constant. Both functions tend to one at $+i\infty$. Integrating gives the displayed branches. The difference equation $\mathcal F^\Phi(u+1)=\mathcal F^\Phi(u)/\Pi^\Phi(u)$ cancels the change $m\mapsto m+p$.

For $0<u<1$, the Fourier series of the second Bernoulli polynomial gives
$$
 \operatorname{Li}_2(x)+\operatorname{Li}_2(x^{-1})
 =2\pi^2(u^2-u+1/6),\qquad
 \log(1-x)-\log(1-x^{-1})=2\pi i(u-1/2).
$$
Hence
$$
 \mathcal F^\Phi(u)\mathcal F^\Phi(-u)=e^{\pi i(u^2-1/6)},\quad
 \frac{\Pi^\Phi(u)}{\Pi^\Phi(-u)}=-x^{-1},\quad
 \Pi^\Phi(u)\Pi^\Phi(-u)=\frac1{2-x-x^{-1}} .
$$
For two chirals of each sign their product is exactly
$$
 e^{2\pi i p(u^2-1/6)} x^{-2m}(2-x-x^{-1})^{g-1}
 =e^{-2\pi i p u^2-i\pi p/3}(2-x-x^{-1})^{g-1}.
$$
The compensating level $+2$ cancels the first phase on the right since $m=pu$. This cancellation is lost if one uses a zero-contact gauge matrix and the unmodified CKW determinants.

## 4. An exact Wilson trace and a second computation

Take odd $g\ge3$. Use the meromorphic mass limit at a vanishing eigenvalue, distinct from the unintegrated complex of §2. One can start with the two pairs of opposite charges given opposite flavour holonomies within each pair, away from all integral arguments. In the trivial fibre sector $\mathcal F^\Phi$ is regular at zero and the product of $\Pi^\Phi$ factors tends to zero with total order $2(g-1)$. Thus the following unnormalized trace includes that sector by continuation. No evaluation of a divergent integral at zero mass is required.

For an integral relative Wilson charge $\ell$ about a fibre insert $x^\ell$, as in CKW (2.51). The base holonomies give $|k|^{2g}$ and the gauge quotient gives $1/|k|$. With $d=\gcd(|k|,|p|)$, the allowed $u$ are $j/d$ for $0\le j<d$. For even $k$ the weight in [COMPACT §2](COMPACT.md#2-which-flat-sectors-have-a-sign) is $(-1)^{(kp/d^2)j^2}$. For odd $k$ it is one. Let $a=d/2$ when $k$ is even and $kp/d^2$ is odd, and $a=0$ otherwise. In the former case $d$ is even. Since $j^2-j$ is even the weight is $x^a$. We obtain
$$
\begin{aligned}
 \langle x^\ell\rangle_{M_{g,p}}
 &=|k|^{2g-1}e^{-i\pi p/3}
 \sum_{\substack{x^d=1\\\mathrm{fibre\ characters}}}
 x^{\ell+a}(2-x-x^{-1})^{g-1}\\
 &=d\,|k|^{2g-1}e^{-i\pi p/3}
 \sum_{\substack{1-g\le j\le g-1,\ j+\ell+a=0\bmod d\\
                   \mathrm{Laurent\ powers}}}
 (-1)^j\binom{2g-2}{g-1+j}.
\end{aligned}
$$
Indeed $(2-x-x^{-1})^{g-1}=(-x)^{1-g}(1-x)^{2g-2}$. For $g=3,p=k=2$ this gives
$$
 \langle 1\rangle=-512 e^{-2\pi i/3}=512e^{i\pi/3},\qquad
 \langle x\rangle=-512e^{i\pi/3}.
$$
Directly at $u=1/2$ each chiral gives $2 e^{i\pi/12}$, the level $k+2=4$ contributes one, and the measure is $2^6/2$.

For an independent computation use the two-variable Bethe prescription [CKW (2.23), (2.39), (2.43), (2.48)](https://arxiv.org/pdf/1701.03171#page=15). Write $v,y=e^{2\pi i v}$ for the second variable and its exponential. In the gauge weight of §3 the exponentiated derivatives are
$$
 \Pi_{(2)}=x^k,\qquad
 \Pi_b=(-x)^{k+2}y^k\frac{\Pi^\Phi(u)^2}{\Pi^\Phi(-u)^2}
      =(-1)^k x^k y^k .
$$
Thus the vacua have $x^k=1,\ y^k=(-1)^k$. At $x=1$ first displace the matter arguments by opposite flavour parameters within each pair and then take their limit. The mixed equation keeps $x$ fixed, the first diagonal Hessian does not enter its determinant and the handle factor vanishes at this limit. The Jacobian determinant is $-k^2$ since its mixed entries are $k$ and the second diagonal entry is zero. The handle and fibre factors at regular vacua are
$$
 \mathcal H=-k^2(2-x-x^{-1}),\qquad
 \mathcal F=\exp[-\pi i(k u^2+2k u v+1/3)] .
$$
The power $g-1$ removes the handle sign. Summing over $v=1/2+j/|k|$ in $\mathcal F^p$ forces $pu\in\mathbb Z$ and gives $|k|e^{-\pi i kpu}$. The remaining gauge phase is $e^{-\pi i k p(u^2+u)}$. For even $k$ it equals the linking sign. For odd $k$, reduce $k p u^2=(ku)(pu)$ and $kpu=k(pu)$ modulo two. If $pu$ is odd, the denominator of $u$ divides odd $k$ and its numerator is odd, so $ku$ is odd. The phase is one in both cases. This reproduces the first computation including the phase. The Fourier derivation does not require a higher-rank localization contour conjecture.

## 5. Dimensional regularization and global data

In the diagonal integral there is no matter vertex involving the second field. The exact zero in the first diagonal entry of the inverse persists for the common continued gauge kernel of [Stage 47 §1](../stage47/BMHV.md#1-the-continued-gauge-kernel). The determinant of that two-by-two level matrix is $-k^2$ before and after the finite shift. There are no matter self-interaction graphs left. In a contractible chart trivialize the flat line. In Riemannian normal coordinates expand the free elliptic resolvent in the lower symbols of the frame and background connections. Continue the leading denominator to $\bar p^2+\hat p^2$, with the physical numerators and hatted insertions of [Stage 47 §§1–2](../stage47/BMHV.md#2-ward-insertion-and-comparison). At a fixed local degree only finitely many symbol terms can diverge since each successive homogeneous term lowers the momentum degree. Subtract the local Taylor part before projecting. Equating the resulting local extension with the normal products in §2 fixes the finite local source change. Changes of flat trivialization are constant phases and commute with it. Differences on overlapping frame charts are the differences of the respective local extensions with the *same* global Gaussian, so they sum to zero on triple overlaps. This gives a prescription with local BMHV subtractions and a global zero-mode and determinant definition.

The absolute spin Chern–Simons weight and the pure background terms require the compact input of §§2–3 and [COMPACT](COMPACT.md). The local BMHV identity alone cannot determine a torsion character. The kinetic and operator comparison uses one supercharge, while the second one is available on this background for the trace check.
