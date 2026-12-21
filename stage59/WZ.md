# The ungauged Ward identity in ordinary sterile BMHV

[Raw components](README.md) · [Free matrices](paired.py) · [Marked cycles](wz.py) · [Unmarked cycles](unmarked.py) · [Comparison](identity.log)

## 1. Which line breaks the identity?

Take the [Stage 26 transformations](../stage26/mmodel.py#L99-L109). The hatted spinor matrices in a sterile completion occur on lines between the physical and sterile fermions. All interaction ends in this section are physical. With momentum $q$ incoming at the earlier slot, write $p_{\alpha\dot\alpha}=\sigma^\mu_{\alpha\dot\alpha}\bar q_\mu$. The four entries of $p$ are linear coordinates. The scalar and physical spinor contractions are
$$
 \langle\phi^I\bar\phi_J\rangle=\frac{\delta^I{}_J}{q^2},
 \qquad
 \langle\psi_\alpha^I\bar\psi_{\dot\alpha J}\rangle
 =-\frac{p_{\alpha\dot\alpha}}{q^2}\delta^I{}_J,
 \qquad
 \det p=-\bar q^2 .
$$
Suppress the identity on matter. The ordinary auxiliary line is $-1$. Use $Q_-\psi_+=i\sqrt2 F$, $Q_-\bar F=-\sqrt2\partial_{-\dot\alpha}\bar\psi^{\dot\alpha}$. The odd Leibniz rule at $q,-q$ gives
$$
 \begin{aligned}
 \langle (Q_-\psi_+)\bar F\rangle-\langle\psi_+(Q_-\bar F)\rangle
 &=-i\sqrt2+\frac{i\sqrt2}{q^2}
       (p_{+\dot1}p_{-\dot2}-p_{+\dot2}p_{-\dot1})(-1)\\
 &=-i\sqrt2\,\frac{\hat q^2}{q^2}.
 \end{aligned}
$$
The reversed pair has the same value. [paired.log](paired.log) checks the remaining 62 ordered pairs and the arbitrary chiral polarization.

For a direct comparison keep the same scalar and fermion lines and change only the auxiliary line to
$$
 -1+\frac{\hat q^2}{q^2}=-\frac{\bar q^2}{q^2}.
$$
This is a distinct continuation. A local Gaussian realization uses an independent algebraic pair $F_0,\bar F_0$ with covariance $-1$ and a complex scalar with an evanescent vector index, $u^{mI}$, with covariance $\hat g^{mn}\delta^I{}_J/q^2$ against $\bar u^n{}_J$. Use $F^I=F_0^I+\hat\partial_m u^{mI}$ and $\bar F_I=\bar F_{0I}+\hat\partial_m\bar u^m{}_I$ in vertices and sources. The two factors $i\hat q_m,-i\hat q_n$ give the required positive numerator. This derivative shift is triangular with determinant one. It can equivalently be implemented by contracting the two derivatives on each auxiliary line. Only the induced physical Wick functional is used. One must retain its modified contact,
$$
 F^I+\partial^I\bar W=\hat\partial_m u^{mI}
$$
modulo the $F_0$ equation in the absence of other $\bar F_0$ insertions. Products at the source point require subtraction before the physical limit.

## 2. All ways through the matter vertices

Use the cubic vertices first. Before projecting on shell, the local output weight $\Delta-2J_L+3R/2$ is zero. The chiral scalar has $R=2/3$, the fermion $-1/3$, the auxiliary $-4/3$. The individual weights on $\bar\phi,\psi_+,F,\partial_+$ are zero, on $\phi,\psi_-,\bar\psi,\partial_-$ they are two and on $\bar F$ four. A scalar source coupling is stripped with its engineering and spurion degrees. The chosen rigid variation has weight zero.

For a polynomial potential, retain as a single background the complete coefficient of each ordered Hessian entry. For instance the coupling of a degree-$k$ chiral monomial has weight $6-2k$. Its $k-2$ unused ordinary scalars in $\partial_I\partial_J W$ bring the weight to two. The conjugate coefficient has weight zero. These Hessian coefficients and their space derivatives are what enter the cycle integral, with no differentiation of their individual factors before the Taylor expansion. The only zero-weight entries are

| two internal slots | coefficient, in the displayed field order |
|---|---|
| $\phi^I,\phi^M$ | $\partial_I\partial_M\partial_K W\,F^K+\partial_I\partial_M\partial_K\partial_L W\,\psi_+^K\psi_-^L$ |
| $\phi^I,\psi_-^M$ | $\partial_I\partial_M\partial_K W\,\psi_+^K$ before the internal $\psi_-$ |
| $\bar F_I,\bar\phi_M$ | $\partial^I\partial^M\bar W$ |
| $\bar\psi_{\dot1 I},\bar\psi_{\dot2 M}$ | $-\partial^I\partial^M\bar W$ |

The complementary entries have positive weight. For example $\partial_I\partial_J\partial_K W\,\psi_-^K$ has weight two. Entries with a barred spinor from $\bar W$ left outside the two internal slots have weight at least two. Polarizing the unused factors gives exactly these multiplicities, including the two scalar derivatives of the $F$ term.

The rigid transformation is linear off shell. Vary the Wick exponential before integration. The variation of each interaction vanishes after integration by parts and hence only its propagator commutator from §1 remains. Equivalently use the insertion of the varied action with the sign $(-1)^{|\mathcal O|}$ from moving it to the front of the source. The contracted sterile diagrams have the usual two-component identities because the only spinor matrices on physical lines are barred and every hatted identity trace is one in the normalized BMHV spinor trace. [wz.py](wz.py) keeps the quadratic variation, including both kinetic mixings, and all eight individual cubic variations separately.

A one-particle irreducible one-loop graph is a cycle. The defect needs a $\psi_+$ end, necessarily at the source, and a $\bar F$ end. The vertex at the latter end continues with a $\bar\phi$ slot. No second internal $\bar F$ is possible since there is no ordinary internal $F$ in the table.

* Attaching to the first row leaves one $\phi$ and closes on a $\bar\phi$ input.
* Attaching to the second row leaves $\psi_-$, then the last row leaves a barred spinor. It can close on the second $\psi_+$ input.
* It can instead meet one more $\psi_-$ and close with $\phi$ on a $\bar\phi$ input. There are five denominators, two hatted momenta and two minus numerators. Both minus numerators must be loop momenta. Their contraction is $k_{-\dot\alpha}k_-{}^{\dot\alpha}=0$.
* There is no further continuation. An uncut $\phi$ has no remaining $\bar\phi$ partner except the scalar input.

Thus the one-loop Hessian calculation covers arbitrary polynomial $W,\bar W$ as formal interactions. For a longer word only the two selected slots are internal. Move odd slots with their Koszul signs and restore spectators. The marked integrals below are the primitive coefficients of this operation.

## 3. Independent finite differences

Let $R$ on unvaried insertions denote the ordinary graph minus the graph with the auxiliary line of §1 changed, in units $1/(16\pi^2)$. For the two roots without $F$ there is no possible differing line in the table. With one $F$ at the root there is exactly one. Replace its ordinary factor $-1$ by $-\hat k^2/k^2$. This adds one denominator and one hatted pair. The four-dimensional momentum polynomial has the same radial selection.

Use the ordered positions $x_j=\beta+t_j(\alpha-\beta)$, $1>t_1>\cdots>t_n>0$. Put $P$ equal to the sum of the exterior momenta, and $K$ equal to their sum with weights $t_j$. The exponential is $e^{i\beta\cdot P+i(\alpha-\beta)\cdot K}$. In a reversed routing the change of simplex coordinates sends $K$ to $P-K$. For $n=2$ the tensor on the triangle is
$$
 \left(\partial_I\partial_M\partial_K W\,F^K+
       \partial_I\partial_M\partial_K\partial_L W\,\psi_+^K\psi_-^L\right)(x_1)
 \partial^J\partial^M\bar W(x_2).
$$
For $n=3$ the tensor is
$$
 \partial^I\partial^H\bar W(x_1)
 (\partial_H\partial_M\partial_K W\,\psi_+^K)(x_2)
 \partial^J\partial^M\bar W(x_3).
$$

[identity.py](identity.py) adds the two orientations for each distinct exterior assignment. The following are the summed densities in front of these tensors.

| Root with indices $I,J$ at $\alpha,\beta$ | $R$ from unmarked graphs | Rigid breaking from marked graphs |
|---|---|---|
| $\bar\phi,F$ | $1$ | |
| $\bar\phi,\psi_+$ | $0$ | $-i\sqrt2$ |
| $F,\psi_+$ | $-2+i(\alpha-\beta)\cdot(P-K)$ | |
| $\psi_+,F$ | $-2-i(\alpha-\beta)\cdot K$ | |
| $\psi_+,\psi_+$ | $0$ | $\sqrt2(\alpha-\beta)\cdot P$ |

For the middle two entries, two physical spinor numerators contract the dotted slots with opposite undotted rows. In the forward routing their common Gaussian factor, including the Wick sign and hatted pair, is the following sum over the two plus components. With $z=\alpha-\beta$ and a formal plus variable $\ell$,
$$
 -\sum_{\substack{j=1,2\\\text{Gaussian component pairs}}}
  \left.\frac{\partial}{\partial\ell_j}
      \left[(\ell_j-K_j+P_j)e^{-iz\cdot\ell}\right]\right|_{\ell=0}
 =-2+iz\cdot(P-K).
$$
For the other placement omit $P_j$ in the bracket. This gives the table, including the constant $-2$ lost by substituting the stationary momentum before Wick contractions. The direct marked result is $Q_-R(\mathcal O)-R(Q_-\mathcal O)$ in both cases, before any integration by parts.

## 4. The physical operation

In the ordinary scheme the auxiliary equation gives $F^I=-\partial^I\bar W$ in the indicated insertions. In fact integrating by parts in $\bar F_I$ gives no derivative of a source made of $\bar\phi,\psi_+$ alone. In the pole subtraction apply the same derivative to the action counterterm. The finite action difference from the modified auxiliary pairing has no $\bar F$ derivative in this projection. Such a derivative puts two internal $\bar\phi$ slots at the differentiated vertex, and all other zero-weight Hessians lack an internal $F$. A changed auxiliary propagator cannot occur. Use the same equation on the operator and on its varied representative.

Use $T$ for the finite change in the point-operator basis, suppressing the loop unit. On two slots its ungauged part is
$$
 T\big(\bar\phi_I(\alpha)\psi_+^J(\beta)\big)=
 \int_0^1dt_1\int_0^{t_1}dt_2\,
 (\partial_I\partial_M\partial_K W\,\psi_+^K)(x_1)
 \partial^J\partial^M\bar W(x_2).
$$
It vanishes on the other pairs, and the reversed order exchanges the inputs and positions. Extend by one selection of two letters in a word, keeping the remaining letters. At coincident positions the coefficient is $1/2$.

For $Q_0\phi=-i\sqrt2\psi_-$ and $Q_0\psi_+^I=-i\sqrt2\partial^I\bar W$, the first tensor of §3 with $F$ eliminated is $Q_0$ on the first factor of this integrand divided by $i\sqrt2$. The sign of the four-derivative term comes from moving $\psi_-$ past $\psi_+$. Thus the first marked row is $-Q_0T$ on this input.

For the last row use
$$
 \sqrt2(\alpha-\beta)\cdot P\,e^{i\beta\cdot P+i(\alpha-\beta)\cdot K}
 =-i\sqrt2(\partial_{t_1}+\partial_{t_2}+\partial_{t_3})
 e^{i\beta\cdot P+i(\alpha-\beta)\cdot K}.
$$
The common derivative is tangent at the two internal faces. The upper face sets $x_1=\alpha$ and the lower face sets $x_3=\beta$, with opposite sign. The resulting integral is exactly
$$
 T\left((-i\sqrt2\,\partial^I\bar W(\alpha))\psi_+^J(\beta)
            -\psi_+^I(\alpha)(-i\sqrt2\,\partial^J\bar W(\beta))\right).
$$
At equal input positions the two contributions cancel. One derivative of the first input at coincidence gives $-i\sqrt2/6$ times the total derivative of the three-factor tensor. [The test](identity.log) checks the face operation on all 220 monomials through degree nine.

Consequently $16\pi^2 Q_1=TQ_0-Q_0T$ in these physical coefficients. The corrected representative $\mathcal O+\hbar T(\mathcal O)/(16\pi^2)$ intertwines the tree differential through one loop. [TRANSFER](TRANSFER.md) gives the all-order construction with the continued auxiliary contact kept.
