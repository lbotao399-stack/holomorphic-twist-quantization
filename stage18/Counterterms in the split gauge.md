# Counterterms in the split gauge

Continues [The bridge in the split gauge.md](The%20bridge%20in%20the%20split%20gauge.md) (Theorem B: bare vertices). Same theory, same gauge, same engine. Facts (T), (S), (P), (3), (A), (Q), (W) are those of that note.

## 0. Result

**Theorem C.** In the split gauge, take as counterterms of the action and of the composite operators the singular parts in $\varepsilon$, in any of Costello's renormalization schemes. Then:

1. **Counterterms are invisible on cohomology.** Every counterterm, of the action or of an operator in the letters $\bar\phi,\bar\lambda,\psi,F$ and $D_a$, vanishes when all its legs, or all but one, are evaluated on cohomology fields or on contact inputs.
2. **Exact truncation, all orders in $\hbar$:**
$$I^{\rm phys}[L]\circ\iota=I^{\rm hol}[L],\qquad O_R[L]\circ\iota=(\iota_\infty^*O)^{\rm hol}_R[L].$$
   The effective interaction of the original theory, restricted to cohomology fields, is that of the holomorphic theory. The same holds for renormalized operators, with no counterterm of the holomorphic theory.
3. **The bridge with counterterms.** For every $n$, with cohomology external legs, $Q_n^{\rm phys}(O)=Q_n^{\rm hol}(\iota_\infty^*O)$. This holds provided the finite local corrections $J$ that the quantum master equation may require are chosen with the property in 1 (§4).

So the counterterms do not change the bridge of Theorem B. The only scheme freedom that could still enter is the choice of $J$.

## 1. Proof of 1 (induction on the order of the counterterm)

Let $\mathcal C$ be the class of local functionals that vanish when all legs but at most one are evaluated on inputs in $\operatorname{im}\iota$ (projected) or in $\operatorname{im}h'$ (contact inputs). Bare vertices are not in $\mathcal C$; counterterms will be.

Consider a graph of the effective interaction (no heat-kernel line) whose vertices are bare or counterterms of lower order, the latter in $\mathcal C$. Evaluate all its external legs but at most one on projected or contact inputs. Then:

- **Counterterm vertices** have all legs, or all but one, on holomorphic lines, contact lines or such inputs, so they vanish by the induction hypothesis.
- **A bare vertex with a contact leg or contact input** has at most one such leg (T). Its other legs are projected, except possibly the one free external leg. With all three legs projected or contact it vanishes by (3), except the superpotential terms. With the free leg it can survive only as:
  - the superpotential vertex itself, its $\bar F$ or $\psi_1^+$ leg being free or contact;
  - the vertex $F^+[F,c]$ whose $F$ is contact-joined to a superpotential vertex, with $F^+$ free. This is the piece $\bar\phi\bar\phi F^+c$ of `contact_cases.py`.

  ($F\phi\phi$ dies, because $\Pi\phi=0$.)
- **So the graph is a holomorphic graph,** possibly with one superpotential insertion whose $\bar F$, $\psi_1^+$ or $F^+$ leg is external. Holomorphic graphs, with or without such a composite insertion, are finite (Williams; Wang; Theorem thm:williams of the paper). Their singular part is zero.

Hence the new counterterm is in $\mathcal C$. Operator counterterms work the same way. The acyclic part of a letter $\bar\lambda$ can only end on a contact line to $V^+$, i.e. on $A^+[A,c]$, and its leg $A$ is projected to zero. $A$ in $D_a$ or $f_{12}$ is projected to zero as well.

## 2. Proof of 2

With all legs projected, the argument of §1 leaves only holomorphic graphs with the vertex $\iota^*I=I_{\rm hol}$ and, for operators, the letters $\iota^*O=\iota_\infty^*O$; counterterms vanish by 1. No tree of contact lines survives, so $\iota^*=\iota_\infty^*$.

## 3. Proof of 3

Use the formula at the scale $L$ (Proposition 10.1(2)): $s_L^{(a)}=\{I^{(a)}[L],\cdot\}_L$ (plus $\Delta_L$ for $a=1$) acting on $R^{(b)}_LO$. With cohomology external legs only two kinds of term occur:

- **$\{I[L],O_R[L]\}_{K_L}$.** It pairs one free leg of $I$ with one free leg of $O_R$; all other legs are projected.
  - The free-leg components of $I$ are holomorphic, plus legs along $\bar F$, $\psi_1^+$ (superpotential) and $F^+$ (the piece above). Those of $O_R$ are holomorphic, plus legs along $\bar\lambda_{\rm ac}$, $A$, and $F^+$ when a superpotential vertex is attached. Counterterm parts vanish by 1.
  - The heat kernel pairs a coordinate with its BV partner. The partners of $\{\bar F,\psi_1^+,F^+\}$ are $\{\bar F^+,\psi_1,F\}$, which are not among the free legs of $O_R$; the partners of $\{\bar\lambda,A\}$ are not among those of $I$. Only the holomorphic parts are paired: $K_{\rm coh}$ gives the holomorphic bracket.
- **$\Delta_{K_L}O_R[L]$.** It pairs two free legs of $O_R$.
  - The bare part is Theorem B.
  - For counterterm parts, every vanishing mechanism of Theorem B is a pointwise algebraic identity at vertices: (3), the $A$-ideal, the dead leg after $\bar\phi\bar\phi F^+c$, the bubble identity. Each holds for the integrand before integration and for any scalar factors, so it survives taking the singular part. What remains is holomorphic and has no counterterm.

So $Q_n^{\rm phys}(O)|_{\rm coh}=Q_n^{\rm hol}(\iota_\infty^*O)$. $\square$

## 4. The finite corrections $J$ (quantum master equation)

Costello's construction may need finite local terms $J$ for the quantum master equation to hold. They are not singular parts, so §1 does not apply to them.

- **What is shown.** The obstruction restricted to cohomology is the holomorphic obstruction. That one vanishes for adjoint matter, since the symmetrized cubic trace vanishes. The reason: its $K_{\rm ac}$ parts would pair free legs from the set $\{\bar F,\psi_1^+,F^+\}$ with their partners, which do not occur, and the tadpoles $\Delta I$ vanish for commutator vertices.
- **What is needed.** For Theorem C.3 with $J\ne0$, $J$ must vanish on cohomology and must have no free-leg component along $\bar\lambda^+$, $A^+$, $F$, $\bar F^+$, $\psi_1$. These are the partners of the free legs of $O_R$.
- **One-loop evidence** (`obstruction_components.py`, `counterterm_graphs.py`):
  - The one-loop bubbles with one heat-kernel line and one split propagator vanish identically, pointwise in the loop momentum, for every external leg and both positions of the heat kernel (holomorphic part and contact part separately; `bubble_all_legs.py`). In the standard gauge the same bubble has 18 terms for each position.
  - The bubble and the triangle with one contact line and holomorphic lines also vanish identically.
  - The one-loop triangle with one heat-kernel line and split propagators on the two other lines vanishes identically, pointwise in the loop momentum, with **all three external legs free** and for each of the three positions of the heat kernel (`triangle_all_legs.py`). In the standard gauge the same triangle has 462 terms for each position.
  - Consistently, every component listed in §4 vanishes for the triangle: all legs on cohomology, and one leg along $\bar\lambda_{\dot1}^+$, $\bar\lambda_{\dot2}^+$, $A_1^+$, $A_2^+$, $F$, $\bar F^+$ or $\psi_1$ at each of the three vertices, with each position of the heat kernel (`obstruction_components.py`).
  - So the bubble and triangle wheels of the one-loop obstruction vanish identically in the split gauge, and from them no finite correction $J$ is needed at one loop. Wheels with four or more vertices were not computed.

## 4b. Every loop: the local pieces at the ends of the marked edge (`kend_configurations.py`)

**Reduction.** Take a graph of the obstruction at any loop order: one marked edge $K$, split propagators elsewhere, external legs on cohomology except at most one free leg. Each leg of a vertex sits on a holomorphic line or projected leg (P), a contact line (C), $K$, or the free leg (F).

By (T), (3), (A), (Q) a vertex with a C leg, or with an acyclic leg on $K$ or F, vanishes unless it is one of:
- an end of $K$;
- the vertex carrying F;
- a superpotential vertex contact-joined to one of these.

Everything else in the graph is holomorphic. So the non-holomorphic part of every such graph, at every loop, is one of four local pieces, independent of the loop order:

| piece | configuration |
|---|---|
| A | $v(a,b;K)$ joined to $w(K;c,d)$ by $K$, with $a,\dots,d$ projected or one of them free |
| B | the bubble: $v$ and $w$ joined by $K$ and by a contact line |
| C | A with a superpotential satellite contact-joined to $v$ |
| E | A with a contact line from $v$ to a third vertex carrying F |

They were computed with the full 468-term vertices, every species summed, at generic momenta. For A, the full kernel was compared with the kernel restricted to cohomology, $K_{\rm coh}=(\Pi\otimes\Pi)K$, and the acyclic part of the free leg was extracted.

| piece | without superpotential | with superpotential |
|---|---|---|
| A, no free leg | $K$ part on acyclic fields: 0 | 0 |
| A, free leg at each of the 4 positions | $K$ acyclic part 0; acyclic part of the free leg 0 | non-zero, 2 + 4 terms: $(\bar F+\psi_1^+)\,c\,\bar\phi\bar\phi$ and $(\bar F$ or $\psi_1^+)\,\bar\phi\,c\,\bar\phi$ |
| B, no free leg or free leg at either end | 0 | 0 |
| C, free leg at each position | — | 1 term each: $F^+\,c\,c\,\bar\phi\bar\phi$ |
| E | 0 | 3 terms: $F^+\,c\,c\,\bar\phi\bar\phi$ (three orderings) |

**Reading.** Without a superpotential, every non-holomorphic local piece vanishes. So at every loop the components of the obstruction with at most one non-cohomology leg are the holomorphic obstruction, which vanishes. Counterterm insertions do not change this: their vanishing mechanisms are algebraic at vertices and survive taking the singular part.

With a superpotential, every non-zero piece has the form (source) × (composite of $\bar\phi$ and $c$ only). The sources are $F^+$ or $\bar F+\psi_1^+$; the latter is $(Q+\delta)F^+$ and restricts to zero on cohomology. Summed over the holomorphic rest of the graph, such a piece is the source times the loop corrections $\sum_{n\ge1}\hbar^ns_n^{\rm hol}$ of that composite: $\gamma\gamma$, $c\gamma\gamma$ or $cc\gamma\gamma$. These composites contain no antifield-type letter, so all their loop corrections vanish (Corollary cor:truncation(2)). Hence also with a superpotential the obstruction has, at every loop, no component with at most one non-cohomology leg. Here the vanishing comes from summing graphs, not from each local piece.

**Consequence for the finite corrections $J$.**
- **No superpotential.** The ideal $\mathcal A_{\ge2}$ of local functionals with at least two acyclic legs is preserved by $Q+\{I,\cdot\}$: by (3) a bracket with $I$ through an acyclic leg produces another acyclic leg. It is acyclic, because the acyclic fields form a contractible complex with the constant homotopy $h$. The obstruction lies in $\mathcal A_{\ge2}$ and is closed, so $J$ can be chosen in $\mathcal A_{\ge2}$ at every order.
- **With a superpotential.** The term $(\bar F+\psi_1^+)\bar\phi\bar\phi$ lowers the acyclic degree, so this argument is not available as it stands.
- **How such a $J$ can still reach $Q_n$.** Only when it sits at an end of the heat-kernel line: its tadpole, a bubble with a contact line to the other end, or its own contact self-contractions. Deciding this needs the components of the obstruction with two or more acyclic legs, which were not computed.

## 4c. Two acyclic legs, and the B-count: no counterterms and no finite corrections at any loop

**The computation** (`two_free_legs.py`, no superpotential):

| piece | result |
|---|---|
| T1: one vertex, two legs acyclic, third on cohomology | 236 terms for each position of the third leg, all with an A-type third leg ($c$, $\gamma$ or their forms); **no B-type** ($b$, $\beta$ or their forms) |
| T2: contact pair, both free legs acyclic | 0 terms |
| Q2: one free leg at each end of the marked edge | 552 terms beyond $K_{\rm coh}$ for each of the four placements; all projected legs A-type, none B-type |
| Q4: contact partner carrying one free leg, the other free leg at the far end | 457 terms, projected legs A-type |

The two-leg pieces are not zero, but the cohomology letters they carry are always of A-type. This is a general fact (`b_count.py`, with and without the superpotential):

- **(B1)** Every holomorphic vertex term has exactly one B-type leg (147 terms for each of the three positions), or none (the 12 superpotential terms $\gamma\gamma\gamma$).
- **(B2)** No term with an acyclic leg has a B-type cohomology leg. Two acyclic legs: the third is A-type (236 terms each). One acyclic leg: zero, except the superpotential terms $(\bar F,\psi_1^+)\,\bar\phi\bar\phi$, whose cohomology legs are A-type.
- Quartic vertices contain $A_a$, an acyclic field, and their cohomology legs are $V^{(0,1)}$ and $\bar\phi$, both A-type (read off the action).

**The B-count.** Take any connected graph of the original theory in the split gauge: effective interaction, obstruction, any loop order, any external legs.

1. Every holomorphic propagator and the cohomology part $K_{\rm coh}$ of the heat kernel joins a B-type leg to an A-type leg. Contact lines and $K_{\rm ac}$ join acyclic legs.
2. Let $C$ be a connected component of the holomorphic part (vertices with all legs on cohomology). Its unused B-legs are external, so
$$0\le\#\{\text{external B-legs of }C\}=V_{\rm non-\bar W}(C)-E(C)-E_{\rm out}(C)=1-\mathrm{loops}(C)-V_{\bar W}(C)-E_{\rm out}(C).$$
Here $E_{\rm out}(C)$ is the number of lines from $C$ to vertices with an acyclic leg. Each such line ends on an A-leg there (B2), so it uses up a B-leg of $C$.
3. **Hence:** if the graph contains any acyclic leg or line, every holomorphic component is a tree without superpotential vertices, hanging from exactly one line. All loops lie in the acyclic part: vertices with acyclic legs, joined by contact lines and $K_{\rm ac}$.
4. A bare vertex has at most one contact leg (T), and there is one $K$. So the only possible loops there are the bubble (contact line + $K_{\rm ac}$) and the tadpole of $K$ on one vertex. The bubble vanishes for all legs (`bubble_all_legs.py`). The tadpole is $\Delta I=0$: for a semisimple gauge algebra $f^a{}_{ab}=0$ and $\operatorname{tr}_Rt_a=0$, and the supersymmetry terms never pair a field with its own antifield.

**Consequences, at every loop:**
- **Every loop graph is holomorphic.** Any graph with an acyclic leg or line is a tree. Every graph with a loop is a graph of the holomorphic theory, and its external legs see only cohomology components.
- **No counterterms.** Every divergent subgraph is a loop graph, hence holomorphic, hence finite (Williams; Wang). So the original theory in the split gauge needs no counterterm at any order: $I[L]=\lim_{\varepsilon\to0}W(P^{\rm split}(\varepsilon,L),I)$, and its loop part is $I^{\rm hol}[L]\circ p$.
- **No finite corrections.** The obstruction is the holomorphic obstruction. That vanishes when the gauge anomaly does: here the symmetrized cubic trace of the adjoint is zero. So the master equation holds with $J=0$.
- **The bridge is unconditional at every loop.** With no counterterms and $J=0$, Theorem C.3 and Theorem B give $Q_n^{\rm phys}(O)=Q_n^{\rm hol}(\iota_\infty^*O)$ at every loop. The split gauge with no counterterms is an explicit adapted scheme. Other gauges follow by the explicit transport of `stage19`.

This supersedes the open point of §4 and §4b.

## 5. Status

- **Proved, given the finite facts and the finiteness of holomorphic graphs:**
  - Theorem C.1 and C.2 for all orders in $\hbar$ and all $n$;
  - Theorem C.3 for the counterterms that are singular parts.
- **Every loop (§4b):** the obstruction has no component with at most one non-cohomology leg. Without a superpotential this is from the local pieces; with one, it uses the truncation corollary. Hence, without a superpotential, any finite correction can be chosen in $\mathcal A_{\ge2}$.
- **Settled by §4c:** the B-count shows that every graph with an acyclic leg or line is a tree. So no counterterms and no finite corrections are needed at any loop, and the bridge holds unconditionally in the split gauge.
- **Not machine-checked:** the quartic vertices and $\Delta I=0$ (read off the action; semisimple gauge algebra); the finiteness of holomorphic graphs and the holomorphic anomaly cancellation (cited). The letter-type facts (B1), (B2) were checked for this matter content: one adjoint chiral multiplet with a cubic superpotential.
- **Not machine-checked:** the quartic vertices (read off the action); the finiteness theorems (cited).
- **Correction to the bridge note.** Its step (iii) first claimed that the superpotential piece vanishes; that check was vacuous (a colour-ordering mistake). The piece is $\bar\phi\bar\phi F^+c$, and it dies one step later. The note now says so.

## 4d. With the chiral superpotential on (2026-11-22)

§4c was proved with $W$ off. With $W$ on, the charge $\chi=\#\phi+\#\psi_2-\#\phi^+-\#\psi_2^+$ settles it (`stage20/N=4 and the chiral superpotential.md`, `stage20/w_balance.py`): vertices have $\chi\ge0$, $W$ terms $\chi=2$, split-gauge lines are neutral, projected legs have $\chi\le0$. So $W$-dependent counterterms and finite corrections, if any, lie in the acyclic sector $\chi\ge1$ and never enter a graph with cohomology legs. The conclusions of §4c for $Q_n$ hold with $W$ and $\bar W$ on.

The same facts were rechecked in the N=4 matter content (three adjoint chiral multiplets, $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$ and its conjugate) with the engine of `stage21/` (`facts3.json`): (T), (3), (B1), (B2) with $W$ off, and the charges. One-loop $W$ graphs with free legs vanish identically there (`w_loops3.json`).
