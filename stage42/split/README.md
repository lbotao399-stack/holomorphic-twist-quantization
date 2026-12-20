# Split graphs with arbitrary matter

**F1 and D3.** This is the component check in the normalization of [Stage 23](../../stage23/manuscript_cubic.py) and the argument for arbitrary lengths. Use its off-shell action, including the nonminimal pair and the gauge-fermion shift. The free chiral ghost has components $(0,1)$. Each potential starts in degree two. A mass is an interaction. The result compares projected graphs with zero or one marked line, with arbitrary external momenta, before integration. For renormalized operators §4 specifies which subtractions inherit the argument.

Run `python3 stage42/split/certificate.py` from the root. [Source](certificate.py) · [Saved output](certificate.log) · [Original free matrices](../../stage23/manuscript_free.py) · [Paper III, contact lemma and proof](../../papers/III_twist/supp_allloop.tex#L455-L555).

## 1. Remove the chiral vertices first

Use $\chi$ of Paper III. Its values on $\phi,\psi_-$ are $1$, on $\phi^\ddagger,\psi^{\ddagger-}$ are $-1$, and on all other coordinates and derivatives are zero. Write $M$ for the matrix of the free differential on linear functions, $\Pi=\iota\pi$ for the free projector, $h$ for its homotopy, $G_0$ for the standard gauge operator and $G_S=\Pi G_0\Pi+q^2h$ for the split operator at momentum $q$. To read the support of a line from a nonzero column entry $X\mapsto Y$, pair $X$ with the BV dual of $Y$. The following counts are ordered nonzero entries over the exact polynomial ring, after expanding the matrices.

| line | $\chi=0$ | $\chi=1$ |
|---|---:|---:|
| heat kernel $K$ before projection | 40 | 0 |
| $h$ | 21 | 0 |
| $\Pi G_0\Pi$ | 44 | 0 |
| $G_S$ | 57 | 0 |
| $G_0$ | 37 | 6 |

The endpoints tested by $\Pi$ satisfy $\chi\le0$ before applying it, since $\Pi\phi=\Pi\psi_-=0$. This is a column test. For instance $\Pi\phi^\ddagger$ can contain $\bar\psi$. All four source columns $\mathfrak c,\mathfrak f,\bar\phi,\Psi$ and the connection $V_+$ have $\chi=0$. The Stage 23 letter $\Psi$ here is the completed fermion of that heat-kernel calculation. In [the BMHV calculation](../eft/COEFFICIENTS.md) use Paper I's completed fields and antifield convention.

Polarize the cubic action at $(-q,q-p,p)$, with eight independent momentum components. The nonzero component counts are

| sector | $\chi=0$ | $\chi=1$ | $\chi=2$ | zero contact ends | one contact end |
|---|---:|---:|---:|---:|---:|
| vector | 255 | 0 | 0 | 93 | 162 |
| matter with gauge field, partners and antifields | 132 | 72 | 0 | 126 | 78 |
| $W$ | 0 | 0 | 9 | 0 | 9 |
| $\bar W$ | 9 | 0 | 0 | 6 | 3 |

These tests use one nonzero component of each trilinear colour tensor. The polarizations carry respectively the Lie bracket, one generator, or the symmetric third derivative of the potential. Projections, homotopies and the spacetime calculation act on the same species independent of this tensor. The argument for general invariant tensors also follows slotwise. The only negative-charge variables in the interaction occur with their own positive-charge fields in the gauge variations. The quartic vector and matter interactions have charges zero and one. At degree $k$ the two chiral monomials have charges
$$
 \chi(F\phi^{k-1})=k-1,\qquad
 \chi(\psi_+\psi_-\phi^{k-2})=1+k-2=k-1,
$$
and both antichiral ones have charge zero.

On a surviving projected graph, including a possible marked $K$,
$$
 0\le\sum_{\substack{v\\\mathrm{interaction\ vertices}}}\chi(v)
 =\sum_{\substack{j\\\mathrm{external\ slots}}}\chi(X_j)\le0 .
$$
This removes $W$ at any order. A coefficient proportional to $W$ that is freely added to a finite antichiral counterterm is a different normalization condition. A linear chiral term also needs a separate argument. Its $F$ vertex has charge zero.

**Homotopy.** At the part of $M$ preserving $\chi$ the only charged arrows, including all derivative prolongations, are
$$
 \phi\longmapsto-i\sqrt2\,\psi_- ,\qquad
 \psi^{\ddagger-}\longmapsto-i\sqrt2\,\phi^\ddagger .
$$
The inverses have coefficient $i/\sqrt2$. Extend the reversed arrows by the odd Leibniz rule on all jets. Their anticommutator with the charge-preserving free differential counts the four charged species. Divide by that count on each monomial of positive $\chi$. This homotopy commutes with total derivatives. The other six entries of $M$ raise $\chi$ by one. Perturb by them using the finite geometric series at fixed arity, then by interactions in formal coupling order. The antibracket removes zero total charge. Hence the positive-charge subcomplex contracts also for the interacting classical differential, on point insertions and modulo total derivatives. In particular one can solve an exactness problem there without changing the projected coupling.

## 2. Which edges can meet?

Call the $\Pi G_0\Pi$ edges holomorphic and the $h$ edges contact edges. Their scalar heat factors have no effect on the slot tests. The mark splits into $K_H=\Pi K$ and $K_{\rm ac}=(1-\Pi)K$ after §1. Self-adjointness of $\Pi$ for the BV pairing puts the same projector at both ends. The contact edges and $K_{\rm ac}$ have both ends in the complement, by $h\Pi=\Pi h=0$. All leaves are projected.

1. A connection $V_{+\dot a}$ has no ordinary split line and its projection is zero. The two rows of $(\sigma^\mu)_{+\dot a}$ span a rank-two null plane for the Euclidean metric. A mark on $V_+$ against the cubic interaction leaves $V_+\mathfrak c$ by the $V^\ddagger$ vertex. No second mark is available. This removes the nonlinear connection terms in the source. The quartics have two such null-plane legs or one such leg and $\phi$. Neither can use an ordinary split line or survive projection. A marked self-contraction is absent since the quartics contain no antifield. Thus both quartics vanish.
2. Every remaining interaction contains at most one contact end. The printed list in [the log](certificate.log) includes $\lambda^{\ddagger+}$ paired to $\mathfrak c'^\ddagger$ from the gauge shift. This extra end occurs in no interaction. The source columns are fully projected and have no contact end. For higher potentials only the auxiliary top component has a contact end, and the extra scalar legs add none.
3. At a vertex with **one** complementary slot and every other slot projected, the gauge and gauge-matter tensors vanish. The script tests $I^{(3)}((1-\Pi)X,\Pi Y,\Pi Z)$ at all three positions, including the derivative terms. The sole possible remainder is the antichiral auxiliary component with complementary leg in the span of $\bar F,\psi^{\ddagger+}$ and other slots $\bar\phi$. For higher $\bar W$ the additional scalar factors are projected identically. The barred-fermion term has no complementary slot. The same assertion holds for a mass vertex.
4. After removing $W$, every occurrence of $F$ or $F^\ddagger$ in the interaction is in $\mathfrak c F F^\ddagger$. Both have zero projection. There is no ordinary $F^\ddagger$ line. Its only possible partner on $K_{\rm ac}$ is $F$. Therefore every $F$ is used by a marked $F^\ddagger$ end, by equality of their numbers. In particular **no $F$ is available for a contact line**.
5. For the fully projected cubic vertices $\Pi_A$ selects $\mathfrak c,\gamma$ and $\Pi_B$ selects $\mathfrak b,\beta$, including higher forms. The script verifies one $\Pi_B$ leg on the two gauge tensors and none on $\bar W$. Projecting a single leg to $\Pi_B$ already projects the other two there to the total $\Pi$ sector. This last test would fail on $W$ before §1.

## 3. Mixed cycles of every length

Keep only contact lines and $K_{\rm ac}$ in the graph, retaining incidences at vertices, with a self-edge contributing two incidences. This operation deletes every holomorphic line, even when it belongs to a mixed cycle. Every remaining degree is at most one except at the ends of $K_{\rm ac}$. A contact edge with a degree-one end would have to meet $\bar F$ or $\psi^{\ddagger+}$ there by §2.3. Both require $F$ at the opposite end. Section 2.4 excludes this.

Thus both ends of **every** contact line must also carry the mark. The only possibility is a two-vertex bubble consisting of that contact and $K_{\rm ac}$. This step excludes alternating cycles, which do not follow from the matching property alone.

The $K_H$ contribution to such a bubble is zero with the other slots projected by the same degree-one test. Hence compute it with the full mark. For each position the program contracts
$$
 \partial_h\{I^{(3)}(-q,q-p,p),I^{(3)}(q,p-q,-p)\}_{K}
$$
on the specified two lines, leaving the final pair open. It keeps the vector and matter types on each line separate. For vector vertices the common colour contraction is the adjoint quadratic trace. For two gauge-matter vertices it is $\operatorname{tr}_{\mathcal R}(t_A t_B)$ with two matter lines, or the ordered action $\kappa^{AB}(t_A)^I{}_K(t_B)^K{}_J$ with a vector and a matter line, with $\kappa^{AB}$ the inverse invariant metric. Each test has a nonzero reference colour component, as in [Stage 23](../../stage23/manuscript_cubic.py#L240-L264). With $\bar W$ there are too many dual slots. Equivalently its only contact partner is forbidden by §2.4. The seven sector and line-type tests per mark give zero, while substituting $G_0$ for $h$ leaves 34 monomials per mark.

Without contacts a complementary mark joining distinct vertices would need two of the exceptional slots in §2.3. The matrix of $(1-\Pi)K$ pairs no such slots together. For a self-mark, the full tadpole is the divergence of the infinitesimal field action. The ghost and adjoint terms vanish by unimodularity, and the matter trace has factor $1-2+1=0$ for the scalar, spinor and auxiliary, separately on the dual. The projected self-mark has the identical-vertex exterior difference of a Dolbeault delta form and is zero. An ordinary self-contact would need two contact ends. A source has only projected slots. This exhausts the complementary lines for **every** loop number.

## 4. Subtraction and scope

At finite ultraviolet and infrared cutoffs, §3 is an identity after summing the species of each fixed graph with the indicated line types. The proof permits the uncut case. In particular the uncut split Wick expansion restricted to the source columns and projected leaves equals its projected holomorphic expansion.

For singular heat-kernel subtractions use the linear projection onto the divergent scalar functions of the short-time cutoff, acting on distributions with all external jets retained. In a nested subtraction expand contracted vertices back to the original graph. For a subgraph with open slots, external differential matrices and contractions on different slots commute through the singular projection. Explicitly for a cutoff-independent differential matrix $B$ and expansion $\sum_{\substack{j\\\mathrm{asymptotic\ terms}}} f_j(\varepsilon)T_j$, the singular part of the image is
$$
 \sum_{\substack{j\\\mathrm{singular\ terms}}} f_j(\varepsilon)B T_j .
$$
For an outside line keep its cutoff independent until after this operation. Thus a zero boundary tensor remains zero. The slot projectors are polynomial differential operators. For the vertex identities needing momentum conservation use the sum of the momenta at that same vertex before contraction, or equivalently integrate by parts in its variable. In the bubble test the only possible two exceptional vertices share the same two internal momenta, so the cancellation is polynomial before the singular projection. More explicitly one may cut the two bubble edges at the boundary of a subgraph. The remaining slots belong to the same finite-dimensional species space, each cut line is the same scalar kernel times its polynomial matrix for every species, and the projection acts on the common scalar distributions. The exterior momenta at the two bubble vertices are opposite by conservation. Summing their polynomial contractions commutes with taking the singular coefficient. Forests can be grouped with identical underlying edges since a convergent subtraction has zero singular part. Iterating from inner subgraphs proves the assertion for graph-generated singular subtractions. In §1 each subgraph counterterm simply carries the charge of its vertices. This argument does **not** count a new counterterm as an original vertex with one contact end.

For arbitrary prescribed *finite* counterterms the projected graphs need not agree termwise. In particular a new $D^2$ vertex has two contact ends. Their effect must be transferred as bulk couplings and source redefinitions. The component statement here is the split step in the matched calculation. The charge test on $G_0$ and the $V_+$ control both fail in the standard gauge. In BMHV the calculation uses [the transported inverse and the finite comparison](../eft/REDUCTION.md), not a four-dimensional charge test on hatted lines.
