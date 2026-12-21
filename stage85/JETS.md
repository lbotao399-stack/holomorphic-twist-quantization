# Two free pair reversals suffice

[Physical projection and currents](../stage43/OPERATORS.md) · [Constant shift through the heat path](../stage84/SHIFT.md) · [Point map](README.md)

For a free derivation $d$ on a polynomial algebra, take linear pairs $u\mapsto v\mapsto0$ and complementary retained generators. In a pair, $v$ is the actual image of $u$, including its coefficient. On a monomial containing $r>0$ paired generators let $h$ be the odd derivation reversing every $v\mapsto u$ divided by $r$. Set $h=0$ at $r=0$. Projection $p$ sets pairs to zero and $i$ includes the other generators. Thus $1-ip=dh+hd$. On a sum of spaces choose the pairs equivariantly before taking constant invariants. All constructions are linear on insertions.

For a perturbation $\delta$ with $(d+\delta)^2=0$ on the invariant space the four outputs are
$$
 \begin{aligned}
 J&=(1+h\delta)^{-1}i,&
 P&=p(1+\delta h)^{-1},&
 H&=h(1+\delta h)^{-1},\\
 d_{\rm out}&=pdi+p\delta J .
 \end{aligned}                                                     \tag{1}
$$
Multiplying the homotopy identity by the two denominators leaves $h(d\delta+\delta d+\delta^2)h=0$. The side conditions follow from $h^2=hi=ph=0$. Successive applications of (1) agree with one application for the sum of the perturbations, in their filtrations. For example $(1+h\delta_1)(1+H_1\delta_2)=1+h(\delta_1+\delta_2)$.

## 1. Physical projection

At vanishing rigid ghost take $d$ to be the **free** gauge differential with $i_w$. Here the subscripts in $D_k$ count the powers of $\xi^-$ in $\mathbf D(\xi^-)$, so $d$ is the coupling-independent, loop-zero part of $D_0$. Work before gauge fixing or undo its canonical substitution on all duals. The free pairs are obtained by the following pivots.

* Pair the undifferentiated $\mathfrak c$ with $w$, the antighost with the multiplier and their duals in reverse order. Only the ghost sign changes in the Stage 23 substitution.
* Use the Euler jets as the images of independent field-antifield jets. Use the Noether relation as the image of the ghost antifield and its derivatives. The time and Gauss pivots are given [here](../stage43/DESCENT.md#1-point-jets-at-zero-supersymmetry-ghost). Derivatives of the multiplier and its dual have already been paired.
* Use fully symmetric connection jets as preimages of the strictly positive ghost jets. The survivors are the independent on-shell curvature, spinor and matter jets. Equivalently choose complements in the free linear matrix at fixed $\Delta_{\rm can}+J_L$ and ghost number, where $\Delta_{\rm can}$ is engineering dimension and $J_L$ the undotted weight. At fixed coupling monomial there are only finitely many linear slots. At fixed gauge ghost number the same holds for products, since the constant ghost is exterior and $w$ has positive ghost number.

Use (1) for $D_0-d$, ordered first by loops then by interactions. The induced operator vanishes by ghost number. The result is $\iota_{\rm BRST},\pi_{\rm BRST},h_{\rm BRST}$ on the physical gauge space. At zero loop order one may equivalently use independent on-shell **covariant** jets as in [Stage 76 §3](../stage76/TRANSFER.md#3-fixing-the-leading-map). Specify this change of representatives if comparing coordinates. Undifferentiated ghosts have only been eliminated on the free row. Quantum corrections can consume them.

Now perturb by $\mathbf D(1)-D_0$. A rigid insertion with power $k>0$ changes gauge ghost number by $1-k$, and the gauge homotopy changes it by $-1$. The inverse terminates since negative ghost number is bounded at fixed weight and coefficient. For $m$ rigid insertions the shift between the physical endpoints is
$$
 1-\sum_{\substack{1\le j\le m\\\mathrm{rigid\ insertions}}} k_j .
$$
Consequently $m=k_1=1$ is the only possibility. This proves that the resulting $P_{\rm phys},J_{\rm phys},H_{\rm phys}$ have differential
$$
 Q=\pi_{\rm BRST}D_1\iota_{\rm BRST},\qquad
 Q_n=\sum_{\substack{i+j+k=n\\\mathrm{loop\ partitions}}}
       \pi_{\rm BRST}^{(i)} D_1^{(j)}\iota_{\rm BRST}^{(k)} .
$$
Evaluation at $w=0$ recovers the ordinary gauge classes in degree zero by [descent](../stage43/DESCENT.md). It need not recover the full higher gauge cohomology. $D_1$ is fixed by the [local current identity](../stage43/OPERATORS.md#1-two-expansions). No continuation of the split inverse to $\xi^-=0$ occurs.

## 2. Retained projection

In the retained theory match the induced interaction by the [integrated reduction](../stage43/NORMAL.md). Denote the full differential there by $s_{\rm ret}$, including $i_w$. For $d=\bar\partial+i_w$ take the following pairs on point jets.

* On a single slot use the two antiholomorphic derivative symbols and the corresponding form symbols. The free differential replaces each exterior symbol by $-1/2$ times the derivative symbol in the superfield coordinates. Reverse it by $-2$ times exterior multiplication followed by differentiation with respect to that derivative symbol. Divide by antiholomorphic polynomial degree plus exterior degree when positive. Its anticommutator with $\bar\partial$ equals one there. The two images of this contraction and its differential give the pairs.
* The surviving ghost of zero jet degree pairs with $w$. All positive holomorphic derivatives of the ghost survive this step. Extend the reversals from linear slots by the count formula above. In particular one divides by the **number of paired factors** on a product after the single-slot divisions.

In (1) take $\delta=s_{\rm ret}-d$. The retained relative words lie in $\ker h$ and are preserved by $s_{\rm ret}$. At tree level their bare ghost coefficient is the constant gauge action. The interacting point calculation gives strictly differentiated new ghosts at positive loops, as in [Stage 42](../stage42/eft/COEFFICIENTS.md). [Lower exterior components](../stage43/NORMAL.md#3-which-coupling-is-read-by-a-point-operator) do not change that calculation. Therefore $\delta i$ has image in $i$, $J=i$ at this step, and $d_{\rm out}=p s_{\rm ret} i=s$. The projection on a general input still uses every term of $p(1+\delta h)^{-1}$.

For a single test there is no quotient by total derivatives of the **fields**. On an integrated action the corresponding free calculation instead retains the two common exterior symbols by momentum conservation. Interchanging those two operations would lose top-component couplings.

## 3. Actual free jet matrices

The [script](jets.py) uses the same free chiral and vector matrices for both reductions. Each weight $2(\Delta_{\rm can}+J_L)$ is calculated separately. In the component frame of [Stage 81](../stage81/DRESS.md), $q_1+i q_4,\,i q_2+q_3$ have doubled weight three and $i q_2-q_3,\,q_1-i q_4$ have weight one. The vector basis is changed together with its dual by the inverse transpose. Only at weight zero is a constant shift slot adjoined.

For the free gauge matrix choose independent columns and corresponding pivot rows. The inverse of the resulting submatrix extended by zero is $h_0$ with $dh_0d=d$ and $h_0dh_0=h_0$. Then $h=h_0(1-h_0d)$ has $h^2=0$, $dhd=d$ and $hdh=h$. Use independent columns of $1-dh-hd$ as representatives. The script incorporates the rigid term by (1). Independently it contracts the free heat matrix by the split projection followed by the point contraction of §2. No word basis from the first reduction is used to select the second.

On the physical fermion, $d\bar F^{\ddagger I}=-F^I$ in the heat code and the rigid variation of $\psi_+^I$ is $i\sqrt2 F^I$. Consequently (1) gives
$$
 J_{\rm phys}^{(0)}\psi_+^I=\psi_+^I+i\sqrt2\,\bar F^{\ddagger I}
 \quad\text{at zero interaction in Stage 23}.
$$
The projector $1-Mh-hM$ on these linear functions sends the bare $\psi_+^I$ to one third of this expression, and the completion to itself. In the original convention the completion is $\psi_+^I-i\sqrt2\,\bar F^{\ddagger I}$. Thus $F^{(0)}\psi_+^I=i\sqrt2\,\beta^I$. On a product the free corrected inclusion is multiplicative. The correction $-h\delta$ can successively replace any still bare factor. The count division cancels the number of orders of the replacements. Equivalently the product of the corrected factors has zero reverse-pair homotopy and satisfies the chain equation and the projection condition of (1).
