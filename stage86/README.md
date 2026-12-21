# One-loop evaluation on singles and pairs survives both projections

[Heat cuts and counterterms](HEAT.md) · [Flow reversing the free pairs](FLOW.md) · [Point route](../stage85/README.md) · [Exact check](check.log)

## 1. How many entries are needed?

Use the [physical assumptions of Stage 85](../stage85/README.md#1-which-spaces-enter), including the restored solution and the matching of the action. Use minimal heat subtraction on point labels and [the free pair contractions](../stage85/JETS.md). The result also holds for the finite changes specified in §3. One independent point label is allowed to contain any polynomial in jets. The statement concerns the number of factors **in that polynomial**.

Let $T$ be any of the following unital maps on point polynomials, with $T^{(n)}$ its coefficient of $\hbar^n$.

* The physical or retained projection or section in [Stage 85](../stage85/README.md).
* Local gauge transport in either direction, the split graph projection or its section.
* The composite $F$ from a physical gauge class to a relative word, $G$ in the other direction, or its strict version $\widehat G$ with $F\widehat G=1$.

The tree map $T^{(0)}$ is multiplicative. On factors $X,Y$ define the connected one-loop coefficient by subtracting the single-factor terms:
$$
 C_T(X,Y)=T^{(1)}(XY)-T^{(1)}(X)T^{(0)}(Y)-T^{(0)}(X)T^{(1)}(Y).
$$
This is a graded derivation in each argument with multiplication on the target through $T^{(0)}$. For an ordered product of $m$ slots,
$$
 \boxed{\begin{aligned}
 T^{(1)}(X_1\cdots X_m)
 &=\sum_{\substack{i\in\{1,\ldots,m\}\\\mathrm{single\ slots}}}
   (\pm)\,T^{(1)}(X_i)\prod_{k\ne i} T^{(0)}(X_k)\\
 &\quad+
 \sum_{\substack{1\le i<j\le m\\\mathrm{slot\ pairs}}}
   (\pm)\, C_T(X_i,X_j)\prod_{k\ne i,j} T^{(0)}(X_k).
 \end{aligned}}                                                       \tag{1}
$$
The sign is the graded permutation bringing the indicated slots to the front in their original order. Products on the remaining slots keep their original order. For $T=F$ evaluate [Stage 85 (1)–(3)](../stage85/LOOP.md) only on those singles and pairs. In particular the pair of two **covariant** jets includes the connection variations in each. Single-site contractions of the connections are part of the first sum. The input need not be a cycle.

At any composition $T_2 T_1$ the two-slot rule is
$$
 C_{T_2 T_1}(X,Y)=T_2^{(0)}C_{T_1}(X,Y)
   + C_{T_2}(T_1^{(0)}X,T_1^{(0)}Y).
$$
There is no sum over spectator fields in the two active responses. The ordinary one-site chain rule uses $T_2^{(1)}(T_1^{(0)}X)$, which may itself evaluate on a nonlinear expression. For the charge $Q_n$ and the BV variation $s_n$ use a sum over **one** nonempty subset of size at most $n+1$ with the respective nested commutator on that subset. Move the slots to the front before acting with the odd map. In particular $Q_1$ requires singles and pairs too.

For an invariant contraction of noninvariant slots use [the open-slot prescription](FLOW.md#4-open-colour). This gives a way to compute the matrix on invariants. A physical charge or a chain equivalence on isolated coloured states is not claimed.

## 2. Higher powers from the same data structure

Take an even point polynomial $X$ with formal coefficients, making odd slots even by independent odd tests on the right. For a unital linear map $T$ and an operator $D$ killing the unit use
$$
 W_T(X)=\hbar\log T(e^{X/\hbar}),\qquad
 S_D(X)=\hbar e^{-X/\hbar}D(e^{X/\hbar}) .
$$
These are series in the tests at zero. A fixed test degree has only finitely many negative powers before cancellation. Passing through a map and taking an infinitesimal variation give
$$
 W_{T_2 T_1}= W_{T_2}\circ W_{T_1},\qquad
 S_{D'}(W_T(X))=d(W_T)_X\, S_D(X)
 \quad\text{if }D'T=TD .
$$
The differential on $W_T$ denotes differentiation of its polynomial argument. These equations follow by substituting $T(e^{X/\hbar})=e^{W_T(X)/\hbar}$ and differentiating with an independently polarized parameter.

**Bound.** Both series have only nonnegative powers for the maps and differentials above. [HEAT](HEAT.md) proves this for the graphs, counterterms and local master field. [FLOW](FLOW.md) proves it for both reductions, including the physical current. At each test degree a map whose tree term is invertible has an inverse with the same bound. Indeed the linear test term is $T$ itself. The higher test terms of the compositional inverse are solved by that same linear inverse acting on the known terms of lower test degree. Invert $T$ first in the coupling and loop filtrations.

For explicit extraction let $X$ be the sum of $m$ independently tested slots. For a nonempty subset $B$ take the coefficient of its tests in $W_T$ and multiply by $\hbar^{|B|-1}$. Denote the resulting multilinear map by $\kappa_T(B)$. Equivalently it is the cumulant with one copy of $T$ per block:
$$
 \kappa_T(B)=
 \sum_{\substack{\mathcal P\ \mathrm{partition\ of}\ B\\\mathrm{nonempty\ blocks}}}
  (-1)^{|\mathcal P|-1}(|\mathcal P|-1)!\,(\pm)
  \prod_{A\in\mathcal P}T\left(\prod_{i\in A}X_i\right).
$$
Here and below order blocks by first slot and each block internally by the input order. Use the associated Koszul sign. Thus $\kappa_T(B)$ starts at $\hbar^{|B|-1}$. Expanding the exponential back gives
$$
 \boxed{\displaystyle T^{(n)}(X_1\cdots X_m)=
 \sum_{\substack{\mathcal P\ \mathrm{partition\ of\ the\ slots}\\
                 m-|\mathcal P|\le n}}
 (\pm)\!
 \sum_{\substack{n_B\ge |B|-1,\ \sum_{\substack{B\in\mathcal P\\\mathrm{blocks}}} n_B=n\\
                    \mathrm{loop\ assignments}}}
 \prod_{B\in\mathcal P}[\hbar^{n_B}]\,\kappa_T(B).}                       \tag{2}
$$
At one loop this is (1). At two loops the connected terms use at most three slots. Two disjoint one-loop pairs do contribute on four slots, with coefficient one for each partition. In general at most $2n$ slots can occur in positive-order blocks since $|B|\le n_B+1\le2n_B$ for each such block.

For $D$ the coefficient of test degree $r$ from $D_n$ in $S_D$ is $\hbar^{n+1-r}$ times the polarized $r$-fold graded commutator with multiplications evaluated on $1$. Nonnegative powers give the $n+1$ bound. The product formula follows by commuting $D$ successively past the multiplication operators, with the term $D1=0$. There is no disconnected product of two charge insertions in one variation.

## 3. Which finite terms qualify?

A finite source map preserving $1$ qualifies precisely when its cumulants obey the bound in §2. Local changes of elementary coordinates, normal ordering by a prescribed smooth covariance, heat transports, comparison of two such subtractions and the flows of restored bulk generators all qualify. Bulk action counterterms can have any local valence. For example a one-loop vertex with six fields can modify the background response without requiring a six-slot table of source corrections.

A finite operator change can be more general. For an even neutral jet $x$ choose the invertible linear mixing $T=1+\hbar\partial_x^3$ and a commuting test $p$. Then
$$
 T^{(1)}(1)=T^{(1)}(x)=T^{(1)}(x^2)=0,\qquad
 T^{(1)}(x^3)=6,\qquad
 [p^3]\,W_T(px)=\hbar^{-1}.
$$
Dimension and other gradings can be supplied by a spurion, or the output can be multiplied by $x^3$ to preserve the weight. The full [one-loop map](../stage85/LOOP.md) applies by composing that mixing on its specified end. Equations (1)–(2) concern the graph and pair steps before an unrestricted change. This example also distinguishes action counterterms from a choice made independently for each composite.

Run `python3 -B research.py check 86`. [The check](flow.py) uses the auxiliary coefficients of [Stage 81 §4](../stage81/README.md#4-a-finite-vertex-with-arbitrarily-many-contact-ends), tests the homotopy integral against the graph inverse, and reconstructs long polynomials by their connected coefficients.

[The curved check](curvature.py) compares all four defect terms and the integrated homotopy with direct matrix power series. This is a test with algebraic perturbations of two differently weighted pairs.
