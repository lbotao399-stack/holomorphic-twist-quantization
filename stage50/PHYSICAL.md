# The local supersymmetry ghost in four dimensions

[Component calculation](spin.py) · [Output](spin.log) · [Nonlinear restriction](JETS.md)

## 1. Shift before eliminating anything

Use pure old minimal supergravity without gauged R symmetry, complexified about the flat vierbein with zero classical gravitino and auxiliaries. All jets and changes of coordinates are formal at this background. Use [Brandt, hep-th/9609192 v3](https://arxiv.org/pdf/hep-th/9609192), specifically (2.1)–(2.6), (2.11)–(2.17), (2.20), (3.1), (3.3), (5.2), (6.2), Appendices A and B. The ghost is a field. The operation below retains its fluctuations.

The action for fields $\Phi^A$ and their Batalin–Vilkovisky duals $\Phi_A^*$, with $e$ the vierbein determinant, is
$$
 S=\int d^4x\,\big(e L_{\rm grav}-(s\Phi^A)\Phi_A^*\big).
$$
Here $M_{\rm Pl}$ is the Planck mass, $M,\bar M,B_a$ the auxiliary fields, $R$ the supercovariant scalar curvature, $\psi_\mu$ the gravitino and $S_\alpha$ its torsion trace in (3.1). In exactly (5.2) the density is
$$
 M_{\rm Pl}^{-2} L_{\rm grav}=\tfrac12 R
 -2i\psi_\mu\sigma^\mu\bar S+2i S\sigma^\mu\bar\psi_\mu
 -3 B_a B^a-\tfrac{3}{16}M\bar M
 +\tfrac32(\bar M\psi_\mu\sigma^{\mu\nu}\psi_\nu
           +M\bar\psi_\mu\bar\sigma^{\mu\nu}\bar\psi_\nu).
$$
The apparently linear auxiliary terms cancel against those in the curvature and torsion. The dual equation is $s\Phi_A^*=\delta^R S/\delta\Phi^A$.

For the spinor components let $+=1$ and $-=2$. Shift the commuting local ghost $\xi^\alpha$ for supersymmetry by the constant spinor $q$ with $q^-=1,q^+=0$. Its independent dotted partner has zero background. Leave every other coordinate unchanged. This translation preserves the BV form. The constant part of the gauge variation of the gravitino is a derivative of $q$, which is zero. The diffeomorphism ghost $C^\mu$ and Lorentz ghost $C^{ab}$ have variations
$$
 s C^\mu=C^\nu\partial_\nu C^\mu+2i\xi\sigma^\mu\bar\xi,\qquad
 s C^{ab}\big|_{\xi=q,\,\bar\xi=C^\mu=C^{cd}=0}
 =\tfrac12 q\sigma^{ab}q\,\bar M .
$$
Thus the chosen base point is a solution. The second expression has a **linear** term in a fluctuation. The shifted differential is the Taylor substitution in the full action, including this term.

Use the global R weights of (B.3), $+1$ for $\xi,\psi,W$, $-1$ for their conjugates. The gravitino curvature $W$ is defined below. The shift preserves ghost number minus R weight. It also preserves dimension plus half the R weight and doubled undotted spin minus R weight. For the spin count a lower $+$ contributes $1$, a lower $-$ contributes $-1$, with opposite signs for upper slots. The three weights of the constant substitution are zero. The four translation derivatives are fixed by $D_{\alpha\dot\alpha}=\sigma^a_{\alpha\dot\alpha}D_a$ with the supercovariant $D_a$ of (B.1). At the flat background
$$
 \{D_-,\bar D_{\dot\alpha}\}=-2iD_{-\dot\alpha}.
$$
The two plus derivatives are the holomorphic ones.

## 2. A source coefficient that needs checking

In the physical point-jet calculation the equations of motion set $M,\bar M,B,R$, the trace-free Ricci tensor, and the nonchiral and trace parts of the torsion to zero, with their prolongations. These are supercovariant equations. Write $W,\bar W$ for the remaining symmetric rank-three gravitino spinors and $X,\bar X$ for the symmetric rank-four Weyl spinors. In particular
$$
 T_{\alpha\dot\alpha\,\beta\dot\beta\,\gamma}
   =\varepsilon_{\dot\beta\dot\alpha}W_{\alpha\beta\gamma},
\qquad
 F_{\alpha\dot\alpha\,\beta\dot\beta\,\gamma\dot\gamma\,\delta\dot\delta}
   =\varepsilon_{\dot\alpha\dot\beta}\varepsilon_{\dot\gamma\dot\delta}
          X_{\alpha\beta\gamma\delta}
    +\varepsilon_{\alpha\beta}\varepsilon_{\gamma\delta}
          \bar X_{\dot\alpha\dot\beta\dot\gamma\dot\delta}.
$$
In (2.13), $g_{I A}{}^B$ is read from $[\delta_I,D_A]=-g_{I A}{}^BD_B$. A contraction of the Lorentz generator label $I$ uses one copy of each antisymmetric pair, or half the full contraction. Write $F_{AB}{}^I g_{I\gamma}{}^\delta$ for the induced curvature on the undotted rows, and likewise for dotted rows. Use $\varepsilon^{12}=1$, $\varepsilon_{12}=-1$, $\eta=\mathrm{diag}(1,-1,-1,-1)$ and the Pauli matrices of A.1. In particular
$$
 \bar\sigma^{a\,\dot\alpha\alpha}
 =\varepsilon^{\dot\alpha\dot\beta}\varepsilon^{\alpha\beta}
   \sigma^a_{\beta\dot\beta},\quad
 \sigma^a_{\alpha\dot\alpha}\bar\sigma_a^{\dot\beta\beta}
 =2\delta_\alpha^\beta\delta_{\dot\alpha}^{\dot\beta}.
$$
The matrix product for $\bar\sigma$ uses the *transpose* of the Pauli matrix between the two alternating tensors. The inverse conversion of the last two vector slots contributes $1/4$. Contracting the result with $\sigma_{ab}/2$ gives
$$
 F_{+\dot1,+\dot2}{}^I g_{I\gamma}{}^\delta
   =\tfrac12\varepsilon^{\delta\eta} X_{++\gamma\eta},
 \qquad F_{+\dot1,+\dot2}{}^I g_{I\dot\gamma}{}^{\dot\delta}=0 .
$$
For example the upper right entry is $-X_{++++}/2$. The same projection on the auxiliary term of §1 gives $+\bar M/2$ in that entry. On the conjugate of the mixed row of Table B.1 the contraction is
$$
 F_{\alpha,\beta\dot\beta}{}^I g_{I\dot\gamma}{}^{\dot\delta}
   =2i\varepsilon_{\alpha\beta}\varepsilon^{\dot\delta\dot\eta}
           \bar W_{\dot\beta\dot\gamma\dot\eta},\qquad
 F_{\alpha,\beta\dot\beta}{}^I g_{I\gamma}{}^\delta=0 .
$$
[spin.py](spin.py) rebuilds the vector tensors with all polarizations before projecting. It uses the two terms of the mixed row separately.

At linear order in curvature, (B.6) gives
$$
 D_+T_{+\dot1,+\dot2}{}^-=-F_{+\dot1,+\dot2}{}^I g_{I+}{}^-,
 \qquad D_+ W_{+++}=-X_{++++}/2 .
$$
The dotted torsion in Table B.1 is $-\bar T$. Thus $\bar D_{\dot1}\bar W_{\dot1\dot1\dot1}=\bar X_{\dot1\dot1\dot1\dot1}/2$. By (B.7),
$$
 D_+ F_{+\dot1,-\dot1}{}^I
 = D_{+\dot1} F_{+,-\dot1}{}^I-D_{-\dot1}F_{+,+\dot1}{}^I
$$
at this order. On the dotted upper right entry this is
$$
 -\tfrac12 D_+\bar X_{\dot1\dot1\dot1\dot1}
    = 2iD_{+\dot1}\bar W_{\dot1\dot1\dot1}.
$$
Consequently the coefficient on the fully symmetric derivative is $-4i$. The $-8i$ printed in Tables C.2 and C.3 would give $-4iD_{+\dot1}$ in the anticommutator on $\bar W$, contradicting (4.43). The Bianchi value gives $-2iD_{+\dot1}$ as required. Only the rank of this arrow enters the doublet count. All nonlinear coefficients below use (2.13)–(2.17) and Table B.1.

## 3. Removing the equations and the connection jets

Use [Brandt §§3,4.1,6.1](https://arxiv.org/pdf/hep-th/9609192#page=9) for the independent jets at zero differential-form degree. There is a detail concerning the completion at the shifted point. One cannot translate a formal series at the zero ghost to a different point term by term. Construct the following maps directly at the new point.

* Impose the full physical equations and set antifields to zero **as a quotient of complexes**. The ideal is stable because the transformations close off shell, their action on fields contains no antifields, and differentiating invariance expresses the variation of an Euler equation in the Euler ideal. At linear order take independent Euler jets, their antifield preimages, and the Noether-identity combinations of antifields with their ghost-antifield preimages. The Koszul–Tate resolution for the irreducible theory in §6 pairs precisely these directions. Replacing the second coordinate of each pair by the full shifted image of the first is still invertible. At antifield number one the new equation has an additional antifield-number-one term, and at number two the image has an additional number-two term. The linear matrix is triangular in those three levels with the same diagonal. This proves acyclicity of the kernel at linear order. The full substitution is inverted order by order in the fluctuating fields. This also proves the assertion for products by the homotopy reversing the pairs and dividing by their total count. The inverse uses finitely many jets in each coefficient. Setting $M=0$ in the master action at the outset would lose the term in §1.
* The remaining generalized connections of (2.20) at $dx=0$ are
$$
 \widetilde\xi^a=C^\mu e_\mu{}^a,\quad
 \widetilde\xi^\alpha=\xi^\alpha+C^\mu\psi_\mu^\alpha,\quad
 \widetilde\xi^{\dot\alpha}=\bar\xi^{\dot\alpha}-C^\mu\bar\psi_\mu^{\dot\alpha},\quad
 \widetilde C^{ab}=C^{ab}+C^\mu\omega_\mu{}^{ab}.
$$
Here and below $\xi$ includes its background. The complementary coordinates are the symmetrized connection jets of (4.4) and their actual images. At the shifted linear point the derivatives of the unshifted ghosts still have the original unit leading blocks. The extra terms in their images involve fields, not derivatives of the fluctuating ghosts. Equivalently substitute $\xi=q+\text{fluctuation}$ in the polynomial inverse of (4.4)–(4.7) near the invertible frame. Remove the pairs. On the tensors and generalized connections the answer is precisely (2.15)–(2.17), with the on-shell substitutions.
* The independent tensors of (6.2) are $W_j,X_j,\bar W_j,\bar X_j$ for derivative order $j\ge0$. Here the subscript means $j$ iterations of the fully symmetrized vector derivative in (3.4). The dotted and undotted slots are separately symmetric. All dotted slots may be lowered with the displayed tensor. The tensor counts at fixed dimension are finite. The coefficients at a fixed field order in a finite observable remain of finite differential order throughout.

For an all-source lift of this quotient, split the linear complex into the displayed pairs and surviving coordinates. If $h$ reverses pairs on monomials as above, a lift of the linear inclusion $\iota$ in the full differential $s=s_{\rm lin}+\delta$ is $(1+h\delta)^{-1}\iota$. This is the geometric series in increasing fluctuation order. Its perturbative version and the required source counterterms are given in [QUANTUM](QUANTUM.md).
