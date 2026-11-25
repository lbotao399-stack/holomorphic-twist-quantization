# N=4 matter content and the chiral superpotential

In N=1 language, N=4 super-Yang–Mills is the vector multiplet plus three adjoint chiral multiplets, with $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$ and its conjugate $\bar W$. Stages 17–18 used one adjoint chiral multiplet with the antichiral superpotential on and the chiral one off. This note records what changes for N=4.

## What carries over term by term

The N=4 cubic vertex consists of:
- three copies of the gauge–matter vertex, one per flavour, each identical to the one checked;
- superpotential terms whose field types per term ($F\phi\phi$, $\phi\psi\psi$, $\bar F\bar\phi\bar\phi$, $\bar\phi\bar\psi\bar\psi$ and the BV completion $\psi_1^+\bar\phi\bar\phi$) are the same as in the one-flavour case. Only the flavour labels and the colour structure ($f$ instead of $d$) differ.

The two letter-type facts are statements about which field types share a term:
- at most one contact-type leg per term;
- (B1), (B2) for the antichiral superpotential.

So they carry over unchanged. The vertex fact (3) (two cohomology legs and one acyclic leg give zero, except the superpotential terms) and the bubble identity are cancellations. For the gauge–matter terms they hold flavour by flavour. The superpotential vertices cannot sit in a bubble: a bubble needs a contact leg and an acyclic heat-kernel leg on the same vertex, and these vertices have at most one acyclic leg.

## The new point: the chiral superpotential (`chiral_superpotential.py`)

N=4 needs $W\neq0$, and the earlier checks had it off. With $W$ on, in the one-flavour engine:

- **(B2) fails, only through $W$.** The terms $\phi\psi_1\psi_2$ have two acyclic legs ($\phi$, $\psi_2$) and a $\beta$-type cohomology leg ($\psi_1$). No other term violates (B2).
- **Every $W$ term contains $\phi$.** All nine $W$ terms are of type $F\phi\phi$ or $\phi\psi_1\psi_2$.
- **$\phi$ never propagates in the split gauge.** It has no cohomology component and is not of contact type.
- **$\phi^+$ occurs only in $\phi^+[\phi,c]$,** a term that contains $\phi$ again.

**Consequence, at every loop.** In a graph with no external $\phi$, a $\phi$ leg can only sit on the heat-kernel line, which pairs it with $\phi^+$. That vertex is $\phi^+[\phi,c]$, whose own $\phi$ then has nowhere to go. So every graph containing a $W$ vertex has an external $\phi$ leg or vanishes. Hence $W$ drops out of everything restricted to cohomology:
- the effective interaction restricted to cohomology fields;
- the renormalized BPS operators;
- $Q_n$ on BPS operators.

Theorem B holds with $W$ on: its inputs, at most one contact leg per term and the vertex fact (3), were checked with $W$ on in Stages 17–18.

**One loop with $W$ on** (`wheels_with_W.py`). The bubbles and triangles with one heat-kernel line vanish identically for all external legs and every position of the heat kernel, as they do with $W$ off.

## Settled (2026-11-22): $W$ loops cannot reach $Q_n$, at any loop (`w_balance.py`, `w_graph_check.py`)

Earlier open point: graphs with $W$ vertices can contain loops (the B-count does not forbid them, since a $W$ vertex supplies a $\beta$-type leg), so $W$-dependent divergences or master-equation corrections might arise and might reach $Q_n$, e.g. through a tadpole. They cannot. The argument is a charge,
$$\chi=\#\phi+\#\psi_2-\#\phi^+-\#\psi_2^+ .$$

**Facts (machine-checked, one flavour, $W$ and $\bar W$ on):**

| | fact | where |
|---|---|---|
| (χ1) | every term of the gauge-fixed cubic vertex (477 terms) has $\chi\ge0$; the $W$ terms $F\phi\phi$, $\phi\psi_1\psi_2$ have $\chi=2$; the only $\chi=0$ terms with a charged field are $\phi^+[\phi,c]$, $\psi_2^+[\psi_2,c]$; $\chi=1$: $D\phi\bar\phi$, $V\phi\bar\phi$, $V\psi_2\bar\psi$, $\lambda_1\bar\phi\psi_2$, $\bar\lambda\phi\bar\psi$ | `w_balance.py` (1) |
| (χ2) | every line of the split gauge is neutral: holomorphic + contact lines join charged coordinates only as $\phi^+$–$\psi_2$, the heat kernel only as $\phi$–$\phi^+$, $\psi_2$–$\psi_2^+$ (all $40\times40$ pairs). The standard-gauge line $G_0$ is **not** neutral ($\phi$–$\bar\phi$, $\psi_2$–$\bar\psi$) | `w_balance.py` (2) |
| (χ3) | under the cohomology projector, $\phi,\psi_2,\psi_2^+\mapsto0$ and $\phi^+\mapsto v_1\bar\psi_1+v_2\bar\psi_2$ (the 1-form part of $\gamma$): a projected leg has $\chi\le0$; on letters every charged coordinate is zero; letters of $O$ carry no charge | `w_balance.py` (3) |
| (χ4) | the free action has $\chi\in\{0,1\}$; its $\chi=0$ part acts on charged coordinates only as the trivial pairs $\phi\to\psi_2$, $\psi_2^+\to\phi^+$ | `w_balance.py` (4) |
| (Q) | quartic vertices: $[V,V]^2$ ($\chi=0$), seagull $VV\bar\phi\phi$ ($\chi=1$) | by inspection |

**Balance.** In any graph with split-gauge lines, $\sum_v\chi(v)=\sum_{\rm ext}\chi\le0$, so every vertex has $\chi=0$. Hence no $W$ vertex, no $\chi\ge1$ vertex at all.

**Counterterms and corrections.** A graph's output has $\chi=\sum_v\chi(v)$, so every $W$-dependent counterterm has $\chi\ge2$, and the $\chi=0$ part of every counterterm is computed from $\chi=0$ vertices only, i.e. it is the same as with $W$ off (zero, by the B-count). The projection $\pi_0$ onto $\chi=0$ commutes with the RG flow, brackets and $\Delta_L$ and intertwines $Q_{\rm lin}$ with its $\chi=0$ part, so $\pi_0$ of the obstruction equals the $W$-off obstruction (zero). The $W$-dependent obstruction lies in $F^1=\{\chi\ge1\}$, which is stable under $Q+\{I,\cdot\}$ and acyclic (filtration by polynomial degree, then by $\chi$; on the associated graded the trivial pairs give the homotopy $\rho/N$ with $[Q^{(0)},\rho]=N$ commuting with total derivatives). So $J$ can be chosen in $F^1$ at every order. Everything $W$-dependent then has $\chi\ge1$ and is excluded from every graph with cohomology legs by the balance, tadpoles included.

**Result.** $Q_n$ on cohomology, at every loop, is the same with $W$ on or off; Theorems B and C hold with both superpotentials on.

**Graph checks.** Q_1 of $\operatorname{tr}\psi_+D_aD_b\bar\phi$, all three components: (a) $W$ off, (b) $W$ on, (c) $W$ on with every term containing $\phi,\psi_2,\phi^+,\psi_2^+$ deleted: all equal to the holomorphic class, no graph with a $W$ vertex (`w_graph_check.json`). One-loop bubbles with one $W$ vertex, all external legs free: identically zero (`w_balance.json` (5)).

Related fact (`w_exact.py`): the $W$ terms are exact for the linear twisted differential, $W\text{-terms}=-Q_{\rm lin}\operatorname{tr}(\psi_1\phi\phi)$; the primitive has $\chi=2$.

## N=4: built and checked (2026-11-22, [stage21/The N=4 engine.md](../stage21/The%20N%3D4%20engine.md))

The three-flavour engine with $W=\operatorname{tr}\Phi_1[\Phi_2,\Phi_3]$ and its conjugate exists now (`stage21/phys.py`, couplings from the master equation). In it, (χ1)–(χ3), (T), (3), (B1) and (B2) (failing only through $W$) hold term by term. $Q_1$ on all 64 letter pairs agrees with the holomorphic theory with $W$ on, off, or with all charged terms deleted, $\bar W$-dependent outputs included. One-loop $W$ graphs with free legs vanish identically.

## Still open

- The acyclicity of $F^1$ is proved by the homotopy above, not machine-checked beyond (χ4).
- No two-loop graph with $W$ vertices was evaluated (one flavour or three).
