# A constructive shortcut for the physical supersymmetry action

## Notation and scope

We retain the monograph's field, source and propagator normalizations. The local physical differential is

$$
\hat s^{\mathrm{phys}}=s+\hbar s_1^{\mathrm{phys}}+\hbar^2s_2^{\mathrm{phys}}+\cdots.
$$

This is the **total twisted BV differential**. Its loop coefficients $s_n^{\mathrm{phys}}$ are not, without further reduction, the loop coefficients of the physical Noether charge. The physical charge is $Q_\hbar=\sum_{n\ge0}\hbar^nQ_n$ on the relative BRST module $P=H^0(D_0)$ of the author's Appendix B. Here $D_k$ is the coefficient of the rigid ghost, whereas $s_n^{\mathrm{phys}}$ and $Q_n$ refer to loop order. Section 8 explicitly composes the quantum section with the BRST transfer before identifying the result with the normalized physical $Q_-$. We write the direct holomorphic differential as $\hat s^{\mathrm{hol}}(\bar W(\hbar))$, retaining the matched formal coupling unless rigidity has justified $\bar W(\hbar)=\bar W$.

The maps $R_L^{\mathrm{phys}}$, $R_L^{\mathrm{hol}}$ are the existing Bogoliubov maps; $\mathcal T_{\mathrm{twist},\hbar}$ is the source transfer; $\iota_\infty^*$ is its classical projection; and $\pi_\infty^*$ is the classical section. The symbol $h_\infty^*$ denotes the extension of the monograph's signed-transpose homotopy $h^*$ to the classical local-operator deformation retraction, including its classical interaction trees. The suffix $\hbar$ on a section or homotopy means its quantum correction, and $[\hbar^n]$ extracts a coefficient. The superscript $\mathrm{HPL}$ temporarily distinguishes the section produced by the existing homological perturbation construction from the section matched to the specified transfer. These are extensions of existing maps, with no change of physical normalization.

The distinction proved below is necessary:

1. Holomorphic graphs calculate the exact total BV action on an explicitly constructed subcomplex of quantum-completed representatives; the further BRST transfer gives an exact formula for the physical supersymmetry action on the corresponding physical operators.
2. A prescribed standard-gauge operator basis additionally requires its source matching. The holomorphic target alone does not determine every raw coefficient on the physical BV complex.

The result assumes the local source-renormalization and power--logarithm hypotheses proved or specified in Stage 22, and a local classical deformation retraction on the chosen complete operator complex. The physical interpretation also requires the relative module, the bounded ghost and Lorentz filtrations and the quantum BRST contraction of Appendix B, together with the joint current/composite Ward normalization in the companion note. The maps act within that relative module; they need not commute separately with $D_0$ after specialization of the rigid ghost. No universal equality of individual physical and holomorphic graphs is an assumption of this theorem.

## 1. Fix the original physical prescription before computing the transfer

Fix the physical bulk couplings, the normalization of the renormalized supersymmetry current, the standard gauge, and the singular and finite parts of the operator source prescription. In particular, the given bare source action has the form

$$
I^{B}(\varepsilon;J)=I^{B}(\varepsilon)+J\mathcal O^{B}(\varepsilon)+O(J^2).
$$

The ordinary source graphs determine

$$
R_L^{\mathrm{phys}}\mathcal O
=\left.\partial_J I^{\mathrm{phys}}[L;J]\right|_{J=0}
=\left.\hbar\,\mathcal S_L(I)^{-1}
                 \partial_J\mathcal S_L(I+J\mathcal O)\right|_{J=0}.
$$

The bulk effective action determines the finite-scale operator

$$
\hat s_L^{\mathrm{phys}}
=Q_{\mathrm{BV}}+\{I^{\mathrm{phys}}[L],-\}_L+\hbar\Delta_L.
$$

The source-linear Ward identity is

$$
\hat s_L^{\mathrm{phys}}R_L^{\mathrm{phys}}
=R_L^{\mathrm{phys}}\hat s^{\mathrm{phys}}.
\tag{1}
$$

The inverse Bogoliubov map below means reconstruction of a renormalized local source input from its compatible effective-observable family. It is not an inverse on all arbitrary nonlocal functionals. On this image, (1) gives the exact, computable expression

$$
\hat s^{\mathrm{phys}}
=(R_L^{\mathrm{phys}})^{-1}
\bigl(Q_{\mathrm{BV}}+\{I^{\mathrm{phys}}[L],-\}_L+\hbar\Delta_L\bigr)
R_L^{\mathrm{phys}}.
\tag{2}
$$

Every input on the right is ordinary bulk/source data or the fixed BV kernel. No previously evaluated local composite coefficient $s_n^{\mathrm{phys}}$ is an input. The Laplacian is a specified algebraic contraction, not an unknown Ward vertex.

For completeness, put $s_L^{(0)}=Q_{\mathrm{BV}}+\{I^{(0)}[L],-\}_L$, $s_L^{(1)}=\Delta_L+\{I^{(1)}[L],-\}_L$ and $s_L^{(n)}=\{I^{(n)}[L],-\}_L$ for $n\ge2$. The coefficients of (1) are exactly

$$
\begin{aligned}
R_L^{(0)}s_1^{\mathrm{phys}}
={}&s_L^{(1)}R_L^{(0)}+s_L^{(0)}R_L^{(1)}-R_L^{(1)}s,\\
R_L^{(0)}s_2^{\mathrm{phys}}
={}&s_L^{(2)}R_L^{(0)}+s_L^{(1)}R_L^{(1)}+s_L^{(0)}R_L^{(2)}
   -R_L^{(1)}s_1^{\mathrm{phys}}-R_L^{(2)}s,\\
R_L^{(0)}s_3^{\mathrm{phys}}
={}&s_L^{(3)}R_L^{(0)}+s_L^{(2)}R_L^{(1)}+s_L^{(1)}R_L^{(2)}+s_L^{(0)}R_L^{(3)}\\
&-R_L^{(1)}s_2^{\mathrm{phys}}-R_L^{(2)}s_1^{\mathrm{phys}}-R_L^{(3)}s.
\end{aligned}
\tag{3}
$$

These formulas also specify precisely which ordinary physical data are required through three loops. A bulk existence theorem alone does not supply numerical values for those data in an externally fixed subtraction prescription.

## 2. Compute the source comparison before inserting a Ward variation

Apply the ordinary source-action construction to $I+J\mathcal O$: dressing, the fixed renormalized gauge comparison, the Gaussian acyclic pushforward, and the chosen matching of the transferred bulk action with the direct holomorphic action. Differentiate this construction at $J=0$.

For the pushforward step the exact formula is

$$
\left(\mathcal T_{\mathrm{push},\hbar}\mathcal O\right)_R[L]
=e^{-\widetilde I[L]/\hbar}\,
\iota^*e^{\hbar\partial_{H_L}}
\left(\mathcal O_R[L]e^{I[L]/\hbar}\right).
\tag{4}
$$

Equivalently, it is the source derivative of

$$
\hbar\log\left(\iota^*e^{\hbar\partial_{H_L}}
                         e^{I[L;J]/\hbar}\right).
$$

Thus the comparison coefficients are sums of ordinary connected source graphs, with the source vertex distinguished but with no composite Ward-variation vertex. Gauge-family graphs may have the already specified parameter-variation propagator $P'_t$; this is gauge-comparison data and is not an unknown $s_n^{\mathrm{phys}}\mathcal O$ insertion. The bulk and source counterterms in these graphs are those of the fixed prescription and its chosen gauge comparison.

It is unnecessary for $I+J\mathcal O$ to satisfy the QME at nonzero $J$ when defining these ordinary graphs. The analytic source-action maps are defined on arbitrary local source inputs. The bulk QME at $J=0$ and the finite-cutoff identities subsequently imply

$$
\mathcal T_{\mathrm{twist},\hbar}\hat s^{\mathrm{phys}}
=\hat s^{\mathrm{hol}}(\bar W(\hbar))\mathcal T_{\mathrm{twist},\hbar},
\qquad
[\hbar^0]\mathcal T_{\mathrm{twist},\hbar}=\iota_\infty^*.
\tag{5}
$$

The order of this construction matters. The Stage 22 differential-graded source pair $I+J\mathcal O+J'\hat s\mathcal O$ proves compatibility for nonclosed cochains. It cannot be used as the input recipe for computing an unknown $\hat s\mathcal O$. Here (4) and its ordinary dressing/gauge counterparts define the map first; (5) is then a consequence of the Ward identity.

Stage 22 proves finite-jet locality of the shrinking-kernel finite parts and of the dressing terms. Identification with the effective RG family continues to use local renormalized input reconstruction. Finite-part extraction is not commuted through a singular RG operator solely on the basis of weak distributional convergence.

## 3. An exact source adaptation, and what it does not assert

The source change can be computed from (4), independently of the desired physical Ward coefficients. The exact closed expression is

$$
dZ_I=
\left(1+\pi_\infty^*
       (\mathcal T_{\mathrm{twist},\hbar}-\iota_\infty^*)\right)^{-1}.
\tag{6}
$$

Indeed,

$$
\iota_\infty^*
\left(1+\pi_\infty^*
       (\mathcal T_{\mathrm{twist},\hbar}-\iota_\infty^*)\right)
=\iota_\infty^*+\mathcal T_{\mathrm{twist},\hbar}-\iota_\infty^*
=\mathcal T_{\mathrm{twist},\hbar},
$$

so $\mathcal T_{\mathrm{twist},\hbar}dZ_I=\iota_\infty^*$. Writing $dZ_I=1+\hbar Z_1+\hbar^2Z_2+\hbar^3Z_3+\cdots$ gives

$$
\begin{aligned}
Z_1={}&-\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)},\\
Z_2={}&-\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(2)}
 +\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)}
  \pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)},\\
Z_3={}&-\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(3)}
 +\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)}
  \pi_\infty^*\mathcal T_{\mathrm{twist}}^{(2)}
 +\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(2)}
  \pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)}\\
&-\pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)}
  \pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)}
  \pi_\infty^*\mathcal T_{\mathrm{twist}}^{(1)}.
\end{aligned}
\tag{7}
$$

The actual finite source term is $\sum_{n,a}\hbar^n\int d^4x\,J_a(x)(Z_n\mathcal O_a)(x)$. It leaves the given physical bulk theory and current unchanged. Its source-label differential is

$$
(dZ_I)^{-1}\hat s^{\mathrm{phys}}dZ_I,
$$

and (5) gives

$$
\iota_\infty^*(dZ_I)^{-1}\hat s^{\mathrm{phys}}dZ_I
=\hat s^{\mathrm{hol}}\iota_\infty^*.
\tag{8}
$$

Equation (8) identifies the differential on the quotient by $\ker\iota_\infty^*$. It does not assert that the original section $\pi_\infty^*$ is a quantum cochain map, nor that the unmodified physical coefficients equal holomorphic coefficients. Constructing such a quantum section is the next step.

## 4. Constructing a quantum section from specified ordinary data

Assume the classical local source complex carries the stated strong deformation retraction:

$$
\begin{gathered}
\iota_\infty^*\pi_\infty^*=1,\qquad
s h_\infty^*+h_\infty^*s=1-\pi_\infty^*\iota_\infty^*,\\
(h_\infty^*)^2=0,\qquad
h_\infty^*\pi_\infty^*=0,\qquad
\iota_\infty^*h_\infty^*=0.
\end{gathered}
\tag{9}
$$

The construction uses the following explicitly supplied perturbation:

$$
\hat s^{\mathrm{phys}}-s
=(R_L^{\mathrm{phys}})^{-1}
\bigl(Q_{\mathrm{BV}}+\{I^{\mathrm{phys}}[L],-\}_L+\hbar\Delta_L\bigr)
R_L^{\mathrm{phys}}-s.
\tag{10}
$$

Thus (10) is evaluated from the already specified unmarked bulk/source data; one does not insert a guessed or previously fitted physical $Q_n$. It is positive in the $\hbar$ filtration. The HPL formulas in the sign convention (9) are

$$
\begin{aligned}
\pi_{\infty,\hbar}^{*,\mathrm{HPL}}
&=\left(1+h_\infty^*(\hat s^{\mathrm{phys}}-s)\right)^{-1}\pi_\infty^*,\\
\iota_{\infty,\hbar}^{*,\mathrm{HPL}}
&=\iota_\infty^*\left(1+(\hat s^{\mathrm{phys}}-s)h_\infty^*\right)^{-1},\\
h_{\infty,\hbar}^{*,\mathrm{HPL}}
&=h_\infty^*\left(1+(\hat s^{\mathrm{phys}}-s)h_\infty^*\right)^{-1}.
\end{aligned}
\tag{11}
$$

All inverses are coefficientwise Neumann series. A coefficient contains finitely many compositions of the known local finite-jet maps. The formulas do not introduce a spacetime Green function. The perturbation lemma is the one already used in the monograph; see Crainic's primary paper, Section 2, with its homotopy sign reversed to match (9).

For a requested input, it is unnecessary to assemble the entire matrix of $\hat s^{\mathrm{phys}}$. The section only needs $h_\infty^*(\hat s^{\mathrm{phys}}-s)$ on $\pi_\infty^*\mathcal O$ and its subsequent iterates. The identity $h_\infty^*\pi_\infty^*=0$ removes the classical retained component of each such variation. Thus the extra physical data are the indicated contractible-sector source contractions; the retained action is supplied by the direct holomorphic calculation. This is the precise reduction in the data required, not a claim that the matching terms vanish or have negligible computational cost.

For an explicit coefficient expansion, the section in (11) is

$$
\begin{aligned}
\pi_{\infty,\hbar}^{*,\mathrm{HPL}}
={}&\pi_\infty^*
-\hbar h_\infty^*s_1^{\mathrm{phys}}\pi_\infty^*\\
&+\hbar^2\left(
-h_\infty^*s_2^{\mathrm{phys}}\pi_\infty^*
+h_\infty^*s_1^{\mathrm{phys}}h_\infty^*s_1^{\mathrm{phys}}\pi_\infty^*
\right)\\
&+\hbar^3\left(
-h_\infty^*s_3^{\mathrm{phys}}\pi_\infty^*
+h_\infty^*s_1^{\mathrm{phys}}h_\infty^*s_2^{\mathrm{phys}}\pi_\infty^*
+h_\infty^*s_2^{\mathrm{phys}}h_\infty^*s_1^{\mathrm{phys}}\pi_\infty^*\right.\\
&\hspace{3.4em}\left.
-h_\infty^*s_1^{\mathrm{phys}}h_\infty^*s_1^{\mathrm{phys}}
 h_\infty^*s_1^{\mathrm{phys}}\pi_\infty^*
\right)+O(\hbar^4).
\end{aligned}
\tag{12}
$$

Here each $s_n^{\mathrm{phys}}$ in the displayed expansion means the coefficient of the explicit expression (10), computed by the ordinary-data recursion (3). Formula (12) is not an assertion that the holomorphic target determines these contractible-sector corrections. In particular, the term $h_\infty^*s_n^{\mathrm{phys}}\pi_\infty^*$ records information lost by projection. If those ordinary physical matching data have not been evaluated, this term is unevaluated and the fixed-prescription representative is not yet calculated.

The same series with its final $\pi_\infty^*$ replaced by $h_\infty^*$ gives the homotopy in (11). This follows directly from the inverse displayed there, term by term.

The HPL section need not be normalized against the particular ordinary source transfer (4). Correct this without solving another Ward problem:

$$
\boxed{
\pi_{\infty,\hbar}^*
=\pi_{\infty,\hbar}^{*,\mathrm{HPL}}
\left(\mathcal T_{\mathrm{twist},\hbar}
                   \pi_{\infty,\hbar}^{*,\mathrm{HPL}}\right)^{-1}.
}
\tag{13}
$$

The expression in parentheses has classical term one. It is a cochain map between the HPL target and the specified direct holomorphic target, so its formal inverse is a cochain map. Consequently,

$$
\boxed{
\mathcal T_{\mathrm{twist},\hbar}\pi_{\infty,\hbar}^*=1,
\qquad
\hat s^{\mathrm{phys}}\pi_{\infty,\hbar}^*
=\pi_{\infty,\hbar}^*\hat s^{\mathrm{hol}}.
}
\tag{14}
$$

The compatible physical homotopy is

$$
\boxed{
h_{\infty,\hbar}^*
=\left(1-\pi_{\infty,\hbar}^*\mathcal T_{\mathrm{twist},\hbar}\right)
h_{\infty,\hbar}^{*,\mathrm{HPL}}.
}
\tag{15}
$$

To verify its identity, the HPL homotopy gives

$$
\hat s^{\mathrm{phys}}h_{\infty,\hbar}^{*,\mathrm{HPL}}
+h_{\infty,\hbar}^{*,\mathrm{HPL}}\hat s^{\mathrm{phys}}
=1-\pi_{\infty,\hbar}^{*,\mathrm{HPL}}
     \iota_{\infty,\hbar}^{*,\mathrm{HPL}}.
$$

Since the projection $1-\pi_{\infty,\hbar}^*\mathcal T_{\mathrm{twist},\hbar}$ commutes with $\hat s^{\mathrm{phys}}$, multiplication on the left gives

$$
\begin{aligned}
\hat s^{\mathrm{phys}}h_{\infty,\hbar}^*
+h_{\infty,\hbar}^*\hat s^{\mathrm{phys}}
={}&\left(1-\pi_{\infty,\hbar}^*\mathcal T_{\mathrm{twist},\hbar}\right)
\left(1-\pi_{\infty,\hbar}^{*,\mathrm{HPL}}
               \iota_{\infty,\hbar}^{*,\mathrm{HPL}}\right)\\
={}&1-\pi_{\infty,\hbar}^*\mathcal T_{\mathrm{twist},\hbar}.
\end{aligned}
\tag{16}
$$

The last equality uses (13): the first factor annihilates $\pi_{\infty,\hbar}^{*,\mathrm{HPL}}$. These formulas also give $\mathcal T_{\mathrm{twist},\hbar}h_{\infty,\hbar}^*=0$, $h_{\infty,\hbar}^*\pi_{\infty,\hbar}^*=0$ and $(h_{\infty,\hbar}^*)^2=0$.

## 5. The representative-level BV calculation theorem

**Theorem.** Fix the physical prescription and ordinary matching data of Sections 1--2. Assume the local source and classical deformation-retraction hypotheses above, including their restriction to the intended relative BRST complex. Use (10)--(15) to construct the matched quantum section and homotopy. Then, for every holomorphic local cochain $\mathcal O$, the operator

$$
\pi_{\infty,\hbar}^*\mathcal O
$$

is an explicitly specified formal linear combination of local operators in the original physical BV quantization, with the original bulk couplings and current normalization. Its total twisted BV variation is exactly

$$
\boxed{
\hat s^{\mathrm{phys}}\bigl(\pi_{\infty,\hbar}^*\mathcal O\bigr)
=\pi_{\infty,\hbar}^*\bigl(\hat s^{\mathrm{hol}}\mathcal O\bigr).
}
\tag{17}
$$

This is an equality of renormalized BV operator cochains. Section 8 gives its exact physical Noether-charge consequence after the separate BRST transfer, still before taking $Q_-$-cohomology. The representative is quantum-completed; identifying it with its leading classical expression without computing its completion is not part of the theorem.

**Proof.** Formula (13) normalizes a cochain section, and (14) is exactly (17). Equivalently, applying the physical Bogoliubov map and using (1) gives

$$
\hat s_L^{\mathrm{phys}}
 R_L^{\mathrm{phys}}\pi_{\infty,\hbar}^*\mathcal O
=R_L^{\mathrm{phys}}\pi_{\infty,\hbar}^*
 \hat s^{\mathrm{hol}}\mathcal O.
$$

Every term is therefore a total BV variation of an operator in the original standard-gauge physical quantization. The claim is not a replacement of that quantization by an unrelated BV model.

For an arbitrary operator $\mathcal O$ in the original physical BV complex, (16) instead gives the exact remainder formula

$$
\boxed{
\hat s^{\mathrm{phys}}\mathcal O
=\pi_{\infty,\hbar}^*\hat s^{\mathrm{hol}}
       \mathcal T_{\mathrm{twist},\hbar}\mathcal O
+\hat s^{\mathrm{phys}}
       h_{\infty,\hbar}^*\hat s^{\mathrm{phys}}\mathcal O.
}
\tag{18}
$$

Indeed, apply $\hat s^{\mathrm{phys}}$ to (16), use its square-zero identity, and use (14). The second term has the explicit primitive $h_{\infty,\hbar}^*\hat s^{\mathrm{phys}}\mathcal O$. It cannot be discarded in an equality of raw transformations. Exactness for the total twisted differential does not imply exactness for $D_0$. Evaluating this remainder requires the contractible-sector data supplied by (10); (18) is not an algorithm for obtaining that data from the holomorphic target alone.

## 6. Fixed-prescription recursions through three loops

Let $\pi_{\infty,\hbar}^*=\pi_\infty^*+\sum_{n\ge1}\hbar^n[\hbar^n]\pi_{\infty,\hbar}^*$, with its coefficients computed as above. Expanding (17), without changing the original physical source prescription, gives

$$
\begin{aligned}
s_1^{\mathrm{phys}}\pi_\infty^*
={}&\pi_\infty^*s_1^{\mathrm{hol}}
 +([\hbar]\pi_{\infty,\hbar}^*)s_{\mathrm{hol}}
 -s([\hbar]\pi_{\infty,\hbar}^*),\\
s_2^{\mathrm{phys}}\pi_\infty^*
={}&\pi_\infty^*s_2^{\mathrm{hol}}
 +([\hbar]\pi_{\infty,\hbar}^*)s_1^{\mathrm{hol}}
 +([\hbar^2]\pi_{\infty,\hbar}^*)s_{\mathrm{hol}}\\
&-s_1^{\mathrm{phys}}([\hbar]\pi_{\infty,\hbar}^*)
 -s([\hbar^2]\pi_{\infty,\hbar}^*),\\
s_3^{\mathrm{phys}}\pi_\infty^*
={}&\pi_\infty^*s_3^{\mathrm{hol}}
 +([\hbar]\pi_{\infty,\hbar}^*)s_2^{\mathrm{hol}}
 +([\hbar^2]\pi_{\infty,\hbar}^*)s_1^{\mathrm{hol}}
 +([\hbar^3]\pi_{\infty,\hbar}^*)s_{\mathrm{hol}}\\
&-s_2^{\mathrm{phys}}([\hbar]\pi_{\infty,\hbar}^*)
 -s_1^{\mathrm{phys}}([\hbar^2]\pi_{\infty,\hbar}^*)
 -s([\hbar^3]\pi_{\infty,\hbar}^*).
\end{aligned}
\tag{19}
$$

For a classically closed holomorphic input, the terms ending in $s_{\mathrm{hol}}$ vanish. The exact completion terms and the lower-order physical actions remain. Through order $n$, the algorithm needs the holomorphic coefficients through $n$, ordinary matching coefficients through $n$, and physical actions of lower order on the finitely many completion terms. The matching coefficients themselves require the ordinary data (10). Formula (19) does not remove that requirement.

There is also a projected recursion requiring only the source map rather than its cochain section. Expanding (5) gives

$$
\begin{aligned}
\iota_\infty^*s_1^{\mathrm{phys}}
={}&s_1^{\mathrm{hol}}\iota_\infty^*
 +s_{\mathrm{hol}}\mathcal T_{\mathrm{twist}}^{(1)}
 -\mathcal T_{\mathrm{twist}}^{(1)}s,\\
\iota_\infty^*s_2^{\mathrm{phys}}
={}&s_2^{\mathrm{hol}}\iota_\infty^*
 +s_1^{\mathrm{hol}}\mathcal T_{\mathrm{twist}}^{(1)}
 +s_{\mathrm{hol}}\mathcal T_{\mathrm{twist}}^{(2)}
 -\mathcal T_{\mathrm{twist}}^{(1)}s_1^{\mathrm{phys}}
 -\mathcal T_{\mathrm{twist}}^{(2)}s,\\
\iota_\infty^*s_3^{\mathrm{phys}}
={}&s_3^{\mathrm{hol}}\iota_\infty^*
 +s_2^{\mathrm{hol}}\mathcal T_{\mathrm{twist}}^{(1)}
 +s_1^{\mathrm{hol}}\mathcal T_{\mathrm{twist}}^{(2)}
 +s_{\mathrm{hol}}\mathcal T_{\mathrm{twist}}^{(3)}\\
&-\mathcal T_{\mathrm{twist}}^{(1)}s_2^{\mathrm{phys}}
 -\mathcal T_{\mathrm{twist}}^{(2)}s_1^{\mathrm{phys}}
 -\mathcal T_{\mathrm{twist}}^{(3)}s.
\end{aligned}
\tag{20}
$$

These are fixed-prescription identities for the total BV coefficients. The corresponding physical $Q_n$ recursion is written explicitly in Section 8 after BRST transfer.

## 7. Why the target alone cannot recover every physical coefficient

The manuscript already contains the contractible chiral pair

$$
s\phi^I=-i\sqrt2\,\psi_-{}^I,\qquad s\psi_-{}^I=0,
\qquad
\iota_\infty^*\phi^I=\iota_\infty^*\psi_-{}^I=0.
$$

On this pair, both choices

$$
\begin{aligned}
\hat s^{\mathrm{phys}}\phi^I&=-i\sqrt2\,\psi_-{}^I,
&\hat s^{\mathrm{phys}}\psi_-{}^I&=0,\\
\widetilde{\hat s}^{\mathrm{phys}}\phi^I&=-i\sqrt2(1+\hbar)\psi_-{}^I,
&\widetilde{\hat s}^{\mathrm{phys}}\psi_-{}^I&=0
\end{aligned}
$$

are square-zero and have identical classical differential, identical projection, and identical holomorphic target. The second choice has $s_1^{\mathrm{phys}}\phi^I=-i\sqrt2\psi_-{}^I$, whereas the first has zero. They are related by the finite source change $dZ_I\phi^I=(1+\hbar)\phi^I$, $dZ_I\psi_-{}^I=\psi_-{}^I$. This is a counterexample to reconstruction from target and projection alone. It is an elementary calculation inside the existing contractible pair, not a new field normalization imposed on the manuscript.

The exact amount of information forgotten can also be written without a choice of basis:

$$
\hat s^{\mathrm{phys}}
=\pi_{\infty,\hbar}^*\hat s^{\mathrm{hol}}
    \mathcal T_{\mathrm{twist},\hbar}
+\left.\hat s^{\mathrm{phys}}\right|_{\ker\mathcal T_{\mathrm{twist},\hbar}}
  \left(1-\pi_{\infty,\hbar}^*\mathcal T_{\mathrm{twist},\hbar}\right).
\tag{21}
$$

The second block is contractible, but its matrix entries are not encoded by the first block. To recover a fully specified raw BV differential one must supply that block or equivalent ordinary physical matching data. On the image of the quantum section the second block is zero, giving (17). The chiral-pair example concerns the BV resolution; the companion Ward note supplies a separate finite-source counterexample directly on gauge-invariant physical operators.

## 8. Physical $Q_-$ and BPS-page differentials are distinct

### 8.1 Perform the separate quantum BRST reduction

The source-linear BV operator includes gauge BRST, the Koszul--Tate equation-of-motion resolution and the chosen supersymmetry. Keep the rigid ghost of Appendix B before specializing it:

$$
\mathbf D(\epsilon)=D_0+\epsilon D_1+\epsilon^2D_2+\cdots,
\qquad \hat s^{\mathrm{phys}}=\mathbf D(1).
$$

Every $D_k$ still has its own loop expansion. The physical space is $P=H^0(D_0)$, with the relative conditions of Appendix B; its charge is the operation induced by $D_1$. It is not obtained by simply dropping the gauge-ghost terms of each $s_n^{\mathrm{phys}}$.

Use the Appendix-B BRST contraction $(\iota_{\mathrm{BRST}},\pi_{\mathrm{BRST}},h_{\mathrm{BRST}})$ and its transfer for $\sum_{k\ge1}D_k$, denoted by the suffix $\infty$ in the companion Ward note. These are maps of the relative operator module, and $\pi_{\mathrm{BRST},\infty}\iota_{\mathrm{BRST},\infty}=1$. The quantum BRST contraction itself is computed by the $\hbar$-adic perturbation of a chosen local classical BRST contraction by $D_0(\hbar)-D_0(0)$; it is additional ordinary matching data, not an unknown supersymmetry coefficient. Concentration of the BRST cohomology in ghost number zero forces its transferred BRST differential to vanish. Locality, bounded finite-rank sectors and $\hbar$-flatness are explicit requirements for this construction.

The rigid-ghost transfer then gives, exactly,

$$
Q_\hbar=\pi_{\mathrm{BRST}}D_1\iota_{\mathrm{BRST}},
\qquad
\pi_{\mathrm{BRST},\infty}\hat s^{\mathrm{phys}}
=Q_\hbar\pi_{\mathrm{BRST},\infty}.
$$

Indeed, a transfer term with $r$ factors $D_{a_1},\ldots,D_{a_r}$ has ghost shift

$$
\sum_{j=1}^{r}(1-a_j)-(r-1)=1-\sum_{j=1}^{r}a_j.
$$

Since every $a_j\ge1$ and $P$ has ghost number zero, a nonzero term must have $r=1$ and $a_1=1$. The Lorentz and bounded-filtration conditions in Appendix B make the series defining the transfer meaningful. The normalized joint current/composite Ward identity in the companion note identifies this $Q_\hbar$ with the physical Noether $Q_-$. For the one-current identity used here, that note gives an explicit induction from the local quantum action principle and the constant-ghost source Ward identity; its admissible finite-jet current-extension conditions belong to the ordinary matching requirements.

Compose the preceding identity with (17). This yields the exact **physical calculation formula**

$$
\boxed{
Q_\hbar\bigl(\pi_{\mathrm{BRST},\infty}
                    \pi_{\infty,\hbar}^*\mathcal O\bigr)
=\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*
                    \hat s^{\mathrm{hol}}\mathcal O.
}
\tag{22}
$$

Its two sides are elements of the original physical module $P$, before taking $Q_-$-cohomology. The maps need not commute separately with $D_0$ after the rigid ghost is specialized: the explicit BRST transfer is what implements this reduction. In particular, (22) does not identify each total-BV coefficient $s_n^{\mathrm{phys}}$ with $Q_n$.

An actual $D_0$-closed local representative of the physical input in (22) is

$$
\iota_{\mathrm{BRST}}\pi_{\mathrm{BRST},\infty}
\pi_{\infty,\hbar}^*\mathcal O.
$$

The difference between its $D_1$ variation and the representative of the right side of (22) is explicitly

$$
\begin{aligned}
&D_1\iota_{\mathrm{BRST}}\pi_{\mathrm{BRST},\infty}
             \pi_{\infty,\hbar}^*\mathcal O
-\iota_{\mathrm{BRST}}\pi_{\mathrm{BRST},\infty}
             \pi_{\infty,\hbar}^*\hat s^{\mathrm{hol}}\mathcal O\\
&\qquad=D_0h_{\mathrm{BRST}}D_1\iota_{\mathrm{BRST}}
              \pi_{\mathrm{BRST},\infty}
              \pi_{\infty,\hbar}^*\mathcal O.
\end{aligned}
\tag{23}
$$

To see the equality, replace the second term using (22) and $Q_\hbar=\pi_{\mathrm{BRST}}D_1\iota_{\mathrm{BRST}}$. The difference becomes $(1-\iota_{\mathrm{BRST}}\pi_{\mathrm{BRST}})D_1\iota_{\mathrm{BRST}}\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*\mathcal O$. Insert $1-\iota_{\mathrm{BRST}}\pi_{\mathrm{BRST}}=D_0h_{\mathrm{BRST}}+h_{\mathrm{BRST}}D_0$ and use $D_0D_1\iota_{\mathrm{BRST}}=-D_1D_0\iota_{\mathrm{BRST}}=0$. Thus the physical equality has a specified **BRST-exact** remainder at the level of resolved local representatives.

### 8.2 The physical $Q_1,Q_2,Q_3$ recursion in the original prescription

Writing every coefficient of the composite map explicitly, (22) gives

$$
\begin{aligned}
Q_1\,[\hbar^0](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)
={}&[\hbar^0](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_1^{\mathrm{hol}}\\
&+[\hbar](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_{\mathrm{hol}}
-Q_0[\hbar](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*),\$$2pt]
Q_2\,[\hbar^0](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)
={}&[\hbar^0](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_2^{\mathrm{hol}}\\
&+[\hbar](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_1^{\mathrm{hol}}
+[\hbar^2](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_{\mathrm{hol}}\\
&-Q_1[\hbar](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)
-Q_0[\hbar^2](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*),\$$2pt]
Q_3\,[\hbar^0](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)
={}&[\hbar^0](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_3^{\mathrm{hol}}\\
&+[\hbar](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_2^{\mathrm{hol}}
+[\hbar^2](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_1^{\mathrm{hol}}\\
&+[\hbar^3](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)s_{\mathrm{hol}}
-Q_2[\hbar](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)\\
&-Q_1[\hbar^2](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*)
-Q_0[\hbar^3](\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*).
\end{aligned}
\tag{24}
$$

Here $Q_0$ is the classical physical supercharge. These are identities on the original prescribed physical operators in the image of the classical comparison, with all finite matching and BRST-completion terms displayed. If the holomorphic input is classically closed, exactly the terms ending in $s_{\mathrm{hol}}$ vanish. No other term is discarded.

For a general physical operator, the exact analogue of (18) is

$$
\begin{aligned}
Q_\hbar\mathcal O
={}&\pi_{\mathrm{BRST},\infty}\pi_{\infty,\hbar}^*
 \hat s^{\mathrm{hol}}\mathcal T_{\mathrm{twist},\hbar}
 \iota_{\mathrm{BRST},\infty}\mathcal O\\
&+Q_\hbar\pi_{\mathrm{BRST},\infty}h_{\infty,\hbar}^*
 \iota_{\mathrm{BRST},\infty}Q_\hbar\mathcal O.
\end{aligned}
\tag{25}
$$

Multiply (16) on the left by $\pi_{\mathrm{BRST},\infty}$ and on the right by $\iota_{\mathrm{BRST},\infty}$, use the two BRST-transfer chain identities, and apply $Q_\hbar$ to obtain (25). The last term is $Q_\hbar$-exact in $P$; it need not vanish as a physical operator and need not be $D_0$-exact. Thus (25), unlike (23), does not permit omission of the remainder in a raw physical transformation.

### 8.3 Page differentials involve quantum completions

For a classical cocycle $\mathcal O_0$, a quantum completion satisfies

$$
\begin{aligned}
s\mathcal O_0&=0,\\
s\mathcal O_1+s_1\mathcal O_0&=0,\\
s\mathcal O_2+s_1\mathcal O_1+s_2\mathcal O_0&=0,\\
s\mathcal O_3+s_1\mathcal O_2+s_2\mathcal O_1+s_3\mathcal O_0&=0.
\end{aligned}
$$

Consequently the page obstructions are represented by

$$
\begin{aligned}
d_1[\mathcal O_0]&=[s_1\mathcal O_0],\\
d_2[\mathcal O_0]&=[s_2\mathcal O_0+s_1\mathcal O_1],\\
d_3[\mathcal O_0]&=[s_3\mathcal O_0+s_2\mathcal O_1+s_1\mathcal O_2],
\end{aligned}
\tag{26}
$$

on the corresponding pages, after the preceding obstruction equations have been solved. A nonzero $d_3$ need not be a direct nonzero $s_3\mathcal O_0$. The physical version replaces $s,s_n$ by $Q_0,Q_n$ and uses physical completions. Equations (17) and (22) compare complete differentials on chosen representatives and therefore induce these page comparisons; page isomorphisms alone would not imply those representative-level equations.

## 9. What the shortcut calculates and what remains to be evaluated

The theorem provides a finite order-by-order calculation recipe:

1. Keep the original physical bulk/source prescription fixed and compute its ordinary matching graphs.
2. Match the transferred marginal couplings with $\bar W(\hbar)$, or use the proved rigidity hypothesis to choose $\bar W$.
3. Compute the direct holomorphic differential from the holomorphic kernels.
4. Construct the local quantum section and its source coefficients by (10)--(15), and the quantum BRST contraction from the same ordinary-data prescription.
5. Use (22)--(23) for completed physical representatives, or (24)--(25) for the requested original representatives and their exact remainder. Equations (17)--(21) give the corresponding total-BV identities.

The ordinary comparison data can be reused for every operator in a fixed preserved sector. This avoids introducing an independently fitted composite Ward vertex and proves that holomorphic quantization is a legitimate representative-level method for calculating the original physical supercharge. It is not a general complexity bound: in an arbitrary externally fixed prescription, evaluating the matching data can itself require substantial physical perturbation theory. If those coefficients have not been evaluated in a given sector, the theorem does not claim that the corresponding physical amplitudes have already been calculated.

An all-order statement with the classical dictionary alone additionally requires the chosen physical representatives themselves to give a quantum-invariant comparison, including the BRST reduction. The source adaptation (6) proves the projection identity (8), and does not by itself prove this stronger condition. An explicit component certificate, a valid all-order cancellation theorem, or the computed quantum completion is needed before removing the correction terms in (19) or (24).

## References and dependencies

- The monograph's source-linear Ward identity, finite-cutoff transfer, classical SDR and formal-coupling comparison, in [main.tex](../monograph/main.tex).
- [Stage 22 quantum comparison repairs](../stage22/quantum-comparison-repairs.tex) and [finite source realization](../stage22/source-realization-note.tex), including the local-family and finite-part qualifications.
- [The physical Ward identity and BRST transfer](physical-ward-identity.md), for the normalized Noether current, the Appendix-B contraction, and its explicit equation-of-motion and contact terms.
- M. Crainic, [*On the perturbation lemma, and deformations*](https://www.staff.science.uu.nl/~crain101/pert2.pdf), Section 2. Its convention is $ip=1+dh+hd$; equations (9)--(11) use the monograph's opposite homotopy sign.
- The author's [*Holomorphic Feynman diagrams in four dimensions and the quantum BPS ring*](https://arxiv.org/abs/2611.24160), for the direct holomorphic kernels and the relative-operator setup. The present note supplies the constructive physical matching statement and records the data required for fixed-prescription representatives.
