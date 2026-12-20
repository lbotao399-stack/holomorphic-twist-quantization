# Compact rank-one ABJM, before taking supercharge cohomology

[Flat physical variables](../stage47/PHYSICAL.md) · [Curved complex](SEIFERT.md) · [Finite sums](finite.py)

## 1. Integrate the whole diagonal multiplet

Take the compact group $U(1)_k\times U(1)_{-k}$ with nonzero integer $k$, charge-one Wilson lines and integral magnetic fluxes. We use the product group, with no additional quotient. [ABJM (2.7)–(2.10)](https://arxiv.org/pdf/0806.1218#page=7) and the [rank-one magnetic count](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/161510fc9cf27b8c80154e87cbb3b6e01074f167/subject/physics/abjm/index.md) give the local dualization and character. We keep the torsion action, the lift on insertions and the compact Gaussian measure.

Change variables to $A_b=A_{(1)}-A_{(2)}$ and $A_{(2)}$. The matrix has determinant one. Both fluxes in these coordinates run over all integers. The four chirals $A_1,A_2,B_1,B_2$ have relative charges $1,1,-1,-1$, respectively, and zero second charge. The [quartic trace difference](../stage47/PHYSICAL.md#1-physical-input) is identically zero. Up to a divergence the ordinary Chern–Simons density is
$$
 \frac{k}{4\pi}\left(A_b\wedge dA_b+2A_b\wedge dA_{(2)}\right).
$$
The global meaning of this identity is polarization of the spin action in §2.

Do the same integral change on the full vector multiplets. In the mixed term of [Closset–Kim–Willett (CKW) (3.65)](https://arxiv.org/pdf/1701.03171#page=34), the entries multiplying $D_{(2)},\sigma_{(2)},\lambda_{(2)},\widetilde\lambda_{(2)}$ are $-\sigma_b,-D_b,i\widetilde\lambda_b,i\lambda_b$ with the last spinors in the indicated pairing order. All have the common factor $k/(2\pi)$. No other term depends on these four slots. Their Fourier and Berezin integrals set
$$
 \sigma_b=D_b=\lambda_b=\widetilde\lambda_b=0 .
$$
Equivalently the inverse of the algebraic matrix with first diagonal entry arbitrary, mixed entry $k$ and second diagonal entry zero has vanishing first diagonal entry. No exchange between two matter currents survives. The statement includes the terms from the background scalar $H$ in (3.67). Matter now has its ordinary **free** covariant kinetic action in a compact relative connection.

For $A_{(2)}$ the continuous variations force $dA_b=0$. Integrate its flat holonomies and sum its integral Chern classes as well. A flat $A_b$ is a character of the first integral homology. For any integral cycle $\gamma$ Poincaré dual to the first Chern class of the line in slot $(2)$, the mixed factor is the $k$-th power of this character evaluated on $\gamma$. This follows by representing the class by a thin unit flux transverse to $\gamma$. Moving the flux changes the pairing by an integral of $dA_b$, hence by zero. Equivalently the flat character pairs with the integral class by cup product. On each free generator the integer Fourier series is the periodic delta on the $k$-th power. On a torsion generator of order $p$ the elementary sum is
$$
 \sum_{\substack{j\in\mathbb Z/p\\\mathrm{second\ flux}}}
 e^{2\pi i k m j/p}=p\,{\bf1}_{p\mid km}.
$$
Thus the remaining connection has holonomies in $\mathbb Z_{|k|}$, including on torsion cycles.

Here is the measure calculation. Use the dual circle variable $\tau$ of period $2\pi$ as the trivialization of the $k$-th power. Locally its equation is $kA_b=-d\tau$ in [Stage 47](../stage47/PHYSICAL.md#1-physical-input) conventions, as derived in §3. On a good cover set this trivialization to one. Transition functions are then locally constant $|k|$-th roots of unity. Conversely every such cocycle gives the connection and trivialization. The automorphisms are precisely the finite gauge transformations. This also gives a finite cell calculation of the constrained measure. With one variable in $\mathbb Z_{|k|}$ on each edge, impose zero coboundary on each face by the normalized finite Fourier sum. Divide by $|k|$ at each vertex. On a connected complex with $V$ vertices each class has $|k|^{V-1}$ representatives, since the kernel on vertices consists of constants. Thus each class has weight $1/|k|$. This is the gauge quotient with the vacuum on the two-sphere counted once. In the continuum dualization, every local Fourier pair uses the delta measure, the change from the angle $\tau$ to the gauge angle has $|k|$ preimages and Jacobian $|k|$, and the reciprocal bosonic and fermionic algebraic factors cancel. There is no signature phase from the opposite-level pair. As a normalization test, without matter the product $\Sigma_g\times S^1$ gives $|k|^{2g}$, the dimension of the two opposite compact Chern–Simons spaces. On $S^3$ it gives $1/|k|$.

## 2. Which flat sectors have a sign?

Use the Euclidean curl sign of CKW (C.1). For a flat relative line with torsion first Chern class $t$ on the closed oriented spin three-manifold $M$, write $e^{2\pi i q_s(t)}$ for its unit-level weight in spin structure $s$. On a spin filling with extended curvature $F$,
$$
 q_s(t)=-\frac12\int\frac{F}{2\pi}\wedge\frac{F}{2\pi}\pmod{\mathbb Z}.
$$
Independence follows from even self-intersection on a closed spin four-manifold. Existence for any finite list of line bundles follows also from the spin bordism spectral sequence for a product of copies of $BU(1)$. In total degree three the only possible term is degree-two homology with $\mathbb Z_2$ coefficients. The incoming differential from integral degree four is onto, since the dual Steenrod square sends each degree-two generator to its square. Varying the connection by a closed global one-form does not change the action at flat curvature. Thus it depends only on $t$. Polarizing the filling formula gives the torsion linking pairing $\lambda(t,t')$ in this orientation. In particular
$$
 q_s(jt)=j^2 q_s(t),\qquad 2q_s(t)=\lambda(t,t),\qquad
 k^2q_s(t)=2kq_s(t)=0\pmod{\mathbb Z}\quad(kt=0).
$$
The last two zeros follow by evaluating on $kt$ and by bilinearity. Consequently
$$
 e^{2\pi i k q_s(t)}
 =\begin{cases}
  1 & k\ \text{odd},\\
  e^{\pi i k\lambda(t,t)} & k\ \text{even}.
 \end{cases}
$$
In the second line use any lift of the linking value to $\mathbb Q$. The answer is independent of the spin structure on the allowed gauge sectors. This does not remove the spin and R-bundle choices in the matter integral. The sign is a character on these sectors since $k\lambda(t,t')=0$ modulo integers. In particular it can project a trace onto a different electric sector.

For a check of the linking sign take the degree-$p$ circle bundle $M_{g,p}$ of [CKW (3.1)–(3.6)](https://arxiv.org/pdf/1701.03171#page=24), $p\ne0$. Let $\omega$ be the base area form divided by the area and $dC=2\pi p\,\omega$. Extend the line of base degree $m$ over the disc bundle. Subtract $(m/p)f(d\psi+C)$ from its connection, with $f$ zero near the zero section and one near the boundary. The boundary is flat, with fibre character $e^{-i\oint A_b}=e^{2\pi i m/p}$. In the base, radial, fibre orientation,
$$
 \frac{F}{2\pi}=m(1-f)\omega-\frac{m}{p}\,df\wedge\frac{d\psi+C}{2\pi},
 \qquad
 \int\left(\frac{F}{2\pi}\right)^2
 =-\frac{2m^2}{p}\int_0^1(1-f)\,df=-\frac{m^2}{p}.
$$
This computes $\lambda(m,m)=m^2/p$ by polarization, for any genus. The disc filling need not be spin. We used it only for the mixed pairing or an even level. For $k=p=2$, $m=1$ the weight is $-1$. Simply removing the relative diagonal term on the flat locus would give the wrong sign.

For $h\in H^1(M,\mathbb Z_{|k|})$ write $L_h$ for its flat associated line. Its class is the integral Bockstein $\beta h$ from multiplication by $|k|$ on the integers, up to the choice of inverse character which drops out of the square. In a matter prescription with zero net gauge contact term the answer for insertions independent of the integrated multiplet is
$$
 \frac1{|k|}\sum_{\substack{h\in H^1(M,\mathbb Z_{|k|})\\\mathrm{flat\ bundles}}}
 e^{2\pi i kq_s(\beta h)}\, Z_{\rm matter}(L_h).
$$
Here $Z_{\rm matter}$ includes those insertions. With CKW chiral determinants the compensating integer term is included explicitly in [SEIFERT §3](SEIFERT.md#3-the-finite-contact-term). The formula holds with unintegrated matter zero modes as a sum of Gaussian measures. No quotient by a possibly vanishing partition function has been taken.

## 3. Flux and the composite operator

For the local charge use $D=d-iq A_b$ on a field of relative weight $q$, so $A_b\mapsto A_b+d\theta$. This connection has the opposite sign to the one in the paragraph preceding ABJM (2.7). In real time use the mixed term and multiplier
$$
 \frac1{2\pi}\int \left(k A_b\wedge F_{(2)}-\tau\,dF_{(2)}\right).
$$
The sum over windings imposes integral flux by ordinary Fourier inversion. Integration by parts gives $kA_b+d\tau=0$ and $\tau\mapsto\tau-k\theta$. Inserting $e^{im\tau(x)}$ imposes $dF_{(2)}=2\pi m\,\delta_x$. The relative flux is zero, so the original flux pair is $(m,m)$ in this orientation. Reversing the orientation reverses the flux label. In particular
$$
 \partial_z\!\left(e^{iq\tau/k} X\right)=e^{iq\tau/k}D_z X,\qquad
 e^{iq(\tau+2\pi)/k}X=e^{2\pi iq/k}e^{iq\tau/k}X .
$$
The first relation iterates without choosing a branch on a whole word. A word of total charge $q$ descends precisely for $q=km$. Its lift is $e^{im\tau}$ times the physical covariant word. The free scalar letter lifts to $\phi$ and the odd letter to $-i\bar\psi_-$ as in [Stage 47 §4](../stage47/PHYSICAL.md#4-the-bottom-differential-and-the-gauge-connection). Derivatives lift by the displayed identity. The statement about individual charged letters is in a local trivialization. Only the full dressed word is a point operator.

There is no extra twisted point sector on the linking sphere since $H^1(S^2,\mathbb Z_{|k|})=0$. A ball punctured at any finite collection of points is also simply connected. After the diagonal integration the finite gauge projection is the average over constant transformations. It commutes with the free supersymmetry, the free Wick contraction and the homotopy on the discarded pairs. Therefore the **chain** before taking cohomology is the invariant free operator complex. Its inclusion and projection are obtained by averaging the free ones, with the above lift on the inclusion. Contract the off-shell pairs, then the time and antiholomorphic jets by [Stage 47 §2](../stage47/MATCHING.md#2-the-operator-chain-map). On the remaining holomorphic jets,
$$
 \left(
 {\rm Sym}\{\partial_z^j\boldsymbol\phi^i\}
 \otimes\bigwedge\{\partial_z^j\boldsymbol\psi_i\}
 \right)^{\mathbb Z_{|k|}},\qquad j\ge0,\quad i=1,2,3,4,
 \qquad Q_n=0\quad(n\ge0).
$$
The zero statement applies to the transferred differential in these coordinates. The physical differential on the removed slots is nonzero. The charges of the odd generators are the negatives of the corresponding scalar charges. A scalar jet and its dual have respectively $(R,J)=(1/2,1/4+j),(1/2,3/4+j)$, with $J$ the [twisted spin](../stage47/MATCHING.md#1-match-the-invariant-couplings). Their parities are even and odd. The dressing adds no oscillators, R charge or spin. Both magnetic differences and the Chern–Simons quadratic form on $(m,m)$ vanish.

There are no free contractions between two bottom letters. In physical variables the scalar contracts with a conjugate scalar and the spinor with its opposite spinor. In the reduced description the propagator has positive form degree. Thus the ordinary product in this cohomology is the signed polynomial product, with magnetic degrees adding. Its lift multiplies $e^{im\tau}e^{in\tau}=e^{i(m+n)\tau}$. For example the product of the lifts of $A_1^{|k|}$ and $B_1^{|k|}$ is $(A_1 B_1)^{|k|}$. Moving an electric dressing past the other insertion gives unit phase because the relative flux is zero. The torsion action is trivial on these punctured balls. Products with descendants still use the free propagator. With arbitrary insertions one differentiates the free Gaussian and then takes the same finite projection, including contractions between different sources. These arguments use the matched free normal products. A change of local renormalization acts by the source derivatives of [Stage 43](../stage43/CONTACTS.md).
