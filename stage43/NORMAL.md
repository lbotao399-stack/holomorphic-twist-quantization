# Shifted deformations with arbitrary coupling dimensions

[Component reduction](EXTENSIONS.md) · [Two-chirality proof](FULL.md) · [Rank calculation](tests/check_normal.py) · [Output](tests/normal.log)

Use a fixed nonzero chiral supersymmetry ghost. In the shifted prescription of [SHIFT](SHIFT.md) retain simultaneous constant gauge invariance, dotted rotations, translations and $2J_L-\mathrm{gh}$. The last quantity is the doubled undotted spin minus ordinary gauge ghost number, including the shift variable. The action has value zero, the generator of a canonical flow has value one and the master field takes value minus one on actions. These follow by stripping the single commuting ghost of left weight $1/2$. Couplings are Lorentz scalars with gauge ghost number zero. No $R$ grading or inequality on engineering dimensions enters.

**Statement.** For the tree reductions in [EXTENSIONS](EXTENSIONS.md), at any order in the loop parameter every shifted lower solution with this tree extends. Up to the shifted flows it differs from the reference only by integrated components of gauge-invariant polynomials
$$
 P(\gamma,w_{\dot a}),\qquad
 w_{\dot a}^A=-\tfrac12\partial_{+\dot a}\mathfrak c^A .
$$
Here $w_{\dot a}$ is the odd field strength and $w^A$ without a dotted index is the independent even shift. Components of exterior degree $j=0,1,2$ are allowed with the dotted contractions making their densities scalar. Only $j=2$ can affect the bottom-jet differential. The couplings are formal series. No uniqueness of individual coefficients under nonlinear changes of coordinates is inferred.

## 1. Free cohomology of integrated densities

Eliminate the pairs by the count homotopy in [OPERATORS §3](OPERATORS.md). Filter by the formal interaction coefficients so the retained leading differential is $\bar\partial+i_w$. This works also for a mass, a linear potential and an algebraic auxiliary term. They remain interactions. First compute $\bar\partial$ cohomology in increasing powers of $w$. By [MATCHING §1](MATCHING.md) at positive field number its representatives are common exterior components of polynomials in plus jets, modulo the two holomorphic total derivatives. More explicitly, the common exterior symbol is the sum of the one-form symbols of the individual slots. Picking $j$ symbols out of the two common ones gives exactly the component of the product of superfields. On these representatives $i_w$ replaces an undifferentiated ghost superfield by $w$ in exterior degree zero. This formula is preserved under the identification with the two-variable jet algebra and taking divergences. Field-independent densities are omitted from the interaction.

All components of a given superfield have the same $2J_L-\mathrm{gh}$. In the order $\mathfrak c,\mathfrak b,\gamma,\beta,w$ these values are $-1,2,0,1,-2$. For example $f_{++}$ and $\lambda^{\ddagger-}$ have the same value $2$, as do the one-form and two-form components of $\mathfrak b$. Each plus derivative adds one. Thus a density with $\ell$ shift factors and $d_+$ plus derivatives has value
$$
 -p_{\mathfrak c}+2p_{\mathfrak b}+p_\beta-2\ell+d_+ ,
$$
where $p$ counts the indicated slots. The common exterior label now stays fixed throughout the calculation.

**Integrated shift lemma.** In nonnegative $2J_L-\mathrm{gh}$, a representative killed by $i_w$ modulo the two total derivatives is equivalent to a polynomial without $w$ and without bare ghosts. At positive $w$ degree it is exact modulo these derivatives.

**Proof.** Use the horizontal exterior derivative $d$ in the two plus directions, only for the quotient by the two total derivatives. Its two auxiliary form symbols for this calculation are independent of the common exterior label $j$. Place the density in horizontal degree two and let $i_w$ anticommute with $d$. At positive field number the horizontal contraction of [DESCENT §2](DESCENT.md) uses denominator $m+2-p$ for total momentum degree $m$ and horizontal degree $p<2$. Starting from the hypothesis, descend:
$$
 i_w A_2=d A_1,\qquad i_w A_1=d A_0,\qquad i_w A_0=0 .
$$
For the possible constant obstructions keep track of **coefficient** weights, with no weight assigned to the two auxiliary form symbols. If the initial value of $2J_L-\mathrm{gh}$ is $s\ge0$ and the initial $w$-degree is $\ell$, then at descent length $h$ the obstruction $i_w A_{2-h}$ has value $s-2h-1$ and $w$-degree $\ell+h+1$. A field-independent term would require
$$
 s-2h-1=-2(\ell+h+1),\qquad s=-1-2\ell ,
$$
which is impossible. This is also the check for a possible constant discarded at horizontal degree two.

At a point, $i_w$ and $\mathfrak c^A\partial/\partial w^A$ anticommute to the count of bare ghosts and $w$. Divide by the count on positive-count terms. In particular $A_0=i_w B_0$ since $A_0$ has positive $w$-degree. Then $i_w(A_1+dB_0)=0$, so $A_1+dB_0=i_w B_1$. Finally $i_w(A_2+dB_1)=0$. Apply the point contraction once more at $\ell>0$. At $\ell=0$ the coefficient of each independent $w^A$ forces the corresponding bare-ghost derivative to vanish. This proves the lemma. The homotopy with the bare ghost was used on point polynomials **only after descending**. It does not commute with total derivatives.

In the $\bar\partial$ calculation, if a term is closed for $\bar\partial+i_w$, its lowest $w$-degree is $\bar\partial$-closed. The next equation gives the integrated shift hypothesis on the free representatives. Every superfield representative supplied by the lemma is already $\bar\partial$-closed before going to the quotient, as an integrated functional. A primitive for $i_w$ on those representatives lifts the same way. Remove its full differential and the free boundaries. Continue at higher $w$-degree. The filtration is finite at each fixed order by the dimension and ghost bounds of [DESCENT](DESCENT.md) or, in the retained calculation, positive weights at a fixed monomial of couplings. This proves the free reduction.

## 2. Deformations and their completions

For an action take $s=0$ in the proof. At $w=0$ each ghost carries at least one derivative, so
$$
 0=2p_{\mathfrak b}+p_\beta+(d_+-p_{\mathfrak c}),
 \qquad p_{\mathfrak b}=p_\beta=0,\qquad d_+=p_{\mathfrak c}.
$$
Every ghost has exactly one derivative and no scalar has one. Dotted rotations leave precisely the asserted components with their scalar contractions. For a generator at $s=1$ there can be either one $\beta$ or one additional derivative. For instance $\beta^I u_I(\gamma,w_{\dot a})$ is allowed. Restricting finite changes to linear flavour matrices outside the marginal sector would therefore require extra hypotheses.

A gauge-invariant surviving action term is closed **with the interactions present**. The bracket with another potential is zero because both use only $\mathfrak c,\gamma$. The ghost variation obeys
$$
 \partial_{+\dot a}\big(\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C\big)
   =g C^A{}_{BC}\mathfrak c^B\partial_{+\dot a}\mathfrak c^C .
$$
The gauge part on the surviving term is the simultaneous rotation of all its indices. The Dolbeault part on each component is a divergence. The shift differentiates none of its slots. This calculation also applies to scalar contractions of the one-form component with a dotted tensor supplied by a field strength. At any positive loop order a connected bulk contribution with a potential cannot occur. It would need at least as many lines as vertices, whereas every nonpotential vertex emits at most one and each potential emits zero. The remaining bulk triangle vanishes by the compact gauge trace hypothesis. The compensator and rotation Hamiltonian obey the same terminal identities as in [SHIFT §§2–3](SHIFT.md), independently of which components of the retained fields enter.

Suppose a shifted solution is given through loop order $n-1$. Apply the tree reduction flows. At the first unmatched loop coefficient subtract its lowest interaction-order representative from §1 by **adding that potential to the reference**. Remove the exact part by the shifted flow of its negative primitive at the same loop and interaction order. The difference at this order was closed because both lower solutions satisfy the equation. The interacting part of the classical differential changes only higher interaction orders, and the replacement potential has its own exact completion by the preceding paragraph. Iterate in interaction order, then in loop order. In this procedure the interaction variable can label the total number of nonfree insertions, retaining all individual coefficients for the expansion. The new flows are invertible by reversing time. The final reference extends to every loop order. Reverse the flows to extend the original lower solution.

## 3. Which coupling is read by a point operator?

Take a bottom-jet insertion. A potential component with $j<2$ cannot act on it by the classical bracket. In a cut term with $v$ vertices including the source, $e$ lines and $n=e-v+1$ loops, form saturation requires
$$
 e+1\le 2(v-1)-(2-j),\qquad e\ge2n+1+(2-j) .
$$
The cut contributes two forms, each uncut line one. The source supplies no form degree. The locality and momentum bound of [Stage 42 §2](../stage42/eft/REDUCTION.md) still gives $e\le 2n+1$. Each derivative in the potential contributes equally to required and available momentum degree. Equivalently, all the momenta in the numerator are plus momenta and their fluctuating contractions vanish. After removing contact dressings this argument includes lower cuts. Thus $j<2$ is invisible on every bottom word. The top component gives exactly [the derivative rule](EXTENSIONS.md). The quotient by the included words remains acyclic by the coupling and loop filtrations even in the presence of lower components.

For a full Ward solution select the top potential at each order after this reduction. A desired change of its coefficient is realized by the corresponding antichiral superspace integral with the same invariant tensor, by [EXTENSIONS §2](EXTENSIONS.md). Add it at that loop order to the **physical** solution, together with its conjugate chiral term if imposing the real slice. Its classical variation vanishes under both supersymmetries and the shift. The chiral part has zero top image. [FULL](FULL.md) extends this modified lower solution again. Repeating this fixes a prescribed top potential for the physical charge. A calculation in a specified subtraction scheme must perform the matching before reading that coefficient. This argument does not remove lower components from the whole source functional.

## 4. Exact finite tests

[check_normal.py](tests/check_normal.py) constructs the two divergence matrices on ordered jet monomials and the independent substitution $\mathfrak c^A\mapsto w^A$. It computes kernel modulo incoming images and divergences by sparse rational elimination. No colour or dotted invariance is imposed in this rank test. In 146 nonempty action sectors and 171 generator sectors every class is spanned by representatives with all ghosts differentiated and zero $w$-degree. The $s=-1$ control has three ghosts with derivative bidegree $(1,1)$. With one through four ghost colours it gives dimensions $1,4,10,20$, exactly the symmetric cubics. These classes would have been lost by applying the lemma to the anomaly.
