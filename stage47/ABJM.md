# ABJM. A nonzero two-loop coefficient at every rank above one

[Input and phases](PHYSICAL.md) · [BMHV integral](CUTS.md) · [Projection](MATCHING.md#3-eliminating-the-remaining-chernsimons-pairs) · [Component engine](abjm.py) · [Trace engine](traces.py) · [Output](abjm.log)

## 1. Derivative-free matter inputs

Use the operator convention $\boldsymbol\psi_i=-i\bar\psi_{-,i}$ of [PHYSICAL](PHYSICAL.md), with its matched source corrections. Take invariant polynomials in the bottom matter letters, without derivatives. The **direct** positive-loop result on any such input has just the two-loop operation below. This restriction concerns the input. The output has derivatives of gauge ghosts.

To prove it let $n>0$ be the number of loops. The $n+1$ integrated vertices have at most $n+1$ edges to the root, by the parallel-edge test. At least $n$ internal edges must use dual slots at those vertices. A superpotential or level vertex emits none. Thus there can be at most one. A level vertex vanishes by [CUTS §4](CUTS.md#4-bulk-and-relative-complex). Each cubic has one more gauge ghost than gauge dual before contraction, and the input has neither. Without a potential the number of output ghosts is therefore at least $n+1$. But $3(n+1)-2(2n+1)+(n+1)=2$ bounds the number of outputs from the vertices. This contradicts $n\ge2$.

With one quartic all $n$ cubic vertices must emit along internal edges. Every vertex has a spoke and each spoke starts at an input $\boldsymbol\psi$. A gauge cubic would have no chiral slot for this spoke. Each matter cubic now has only an odd gauge ghost left after using the incoming and outgoing lines. All internal edges must therefore end at the potential. It needs $n+1$ slots including its spoke. Consequently $n\le3$, and real parity leaves $n=2$.

Use the dimensionless coefficient $\widehat Q_2=16\pi^2 Q_2$ of [the three-dimensional convention](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/161510fc9cf27b8c80154e87cbb3b6e01074f167/papers/unified/sections/s13_three.tex#L158-L182). For an ordered triple of input indices $i_1,i_2,i_3$,
$$
\begin{aligned}
 \widehat Q_2(\boldsymbol\psi_{i_1}\boldsymbol\psi_{i_2}\boldsymbol\psi_{i_3})
 =-\frac16\sum_{\substack{\sigma\in S_3\\\mathrm{spoke\ permutations}}}
 \operatorname{sgn}(\sigma)\,
 \rho_A{}^l{}_{i_{\sigma(1)}}\rho_B{}^m{}_{i_{\sigma(3)}}
 \big(\partial_l\partial_{i_{\sigma(2)}}\partial_m W\big)
 \partial\mathbf c^A\,\partial\mathbf c^B .
\end{aligned}
$$
The derivatives with indices act on the chiral field components. To apply the formula to a longer word, select each triple once, move it to the front in input order with the odd permutation sign and leave all other letters on the right. There are no corrections on fewer than three odd matter slots.

For the sign take vertices $0,1,2$ to be matter, potential, matter and root $3$. The ordered edges are $01,03,12,13,23$. The kernel is $\lambda_0\lambda_2/3$. With the first, second and third odd inputs in that order, the initial odd sequence is
$$
 (\boldsymbol\psi_0,\mathbf c_0,\boldsymbol\psi_2,\mathbf c_2,
   \boldsymbol\psi_{i_1},\boldsymbol\psi_{i_2},\boldsymbol\psi_{i_3}).
$$
The subscripts $0,2$ in the first four positions label vertices. The permutation of zero-based positions to the contracted order followed by the survivors is $(0,4,2,5,6,1,3)$, of even sign. The vertex contributes $-W$. The three choices of centre and the factorial give $-(3/3!)/3=-1/6$. All differentiated occurrences of $W$ are already included. Reversing the two tips changes the sign of the input permutation and of the two output ghosts.

## 2. A closed colour formula

Let $N,M$ be the two ranks. Take the singlet
$$
 \mathcal O=\operatorname{Tr}
   (\boldsymbol\psi_{A_1}\boldsymbol\psi_{B_1}\boldsymbol\psi_{A_2} A_1).
$$
Each dual matrix has reversed source and target. Use $L,R$ for the matrices of $\partial\mathbf c$ on the first and second fundamentals in the elementary matrix calculation below. In particular $R$ in a trace is the right gauge matrix. The two actions on $A_i$ are $LA_i-A_i R$, and on $B_i$ they are $RB_i-B_iL$. The two-loop result is
$$
\begin{aligned}
 \frac{k}{4\pi}\widehat Q_2\mathcal O={}&
 -\operatorname{Tr}(A_1B_2)\operatorname{Tr}L\operatorname{Tr}R\\
 &-\frac{2M}{3}\operatorname{Tr}(A_1B_2L)\operatorname{Tr}L
 +\frac{N}{3}\operatorname{Tr}(A_1B_2L)\operatorname{Tr}R\\
 &-\frac{M}{3}\operatorname{Tr}(A_1RB_2)\operatorname{Tr}L
 +\frac{2N}{3}\operatorname{Tr}(A_1RB_2)\operatorname{Tr}R\\
 &-\operatorname{Tr}(A_1B_2L^2)
 -\frac{NM}{3}\operatorname{Tr}(A_1RB_2L)
 -\operatorname{Tr}(A_1R^2B_2).
\end{aligned}
$$

Here is the index contraction giving this polynomial. Number the four cyclic vertex indices of the input $0,1,2,3$ in spaces right, left, right, left. The potential has indices $4,5,6,7$ in spaces left, right, left, right. The positions of the three contracted species in the potential are respectively $(0,1,2)$ and $(0,3,2)$ for the two terms of $W$. For input position $l$ and potential position $j$, identify the potential row with input column $l+1$ and the potential column with input row $l$. At the first tip replace one of the two identifications by its matrix entry. A row replacement is the left action from potential row to input column. A column replacement is minus the right action from input row to potential column. Do the same at the second tip, keeping its odd entry second. Count any index class without surviving entries as $N$ or $M$. Read the other cycles as traces with the sign from restoring their odd order. These are $2\cdot 6\cdot 4=48$ terms. [traces.py](traces.py) does just these identifications. [abjm.py](abjm.py) instead differentiates the explicit quartic on matrix entries. In particular the two give the same 68 terms at equal rank two and 405 terms at equal rank three.

## 3. A physical matter coefficient

At order $\hbar^2$ the transfer of [MATCHING §3](MATCHING.md#3-eliminating-the-remaining-chernsimons-pairs) puts $\partial\mathbf c^A=(\mathsf k^{-1})^{AB}\mu_B$ in this formula. The elementary matrix basis for $t_A$ has level form $-k\operatorname{Tr}/(2\pi)$ on the first factor and $+k\operatorname{Tr}/(2\pi)$ on the second, since $t_A=-iT_A$. Evaluation of $\mu$ on a test matrix gives
$$
\begin{aligned}
 L&=-\frac{2\pi}{k}
 (A_1\boldsymbol\psi_{A_1}+A_2\boldsymbol\psi_{A_2}
  -\boldsymbol\psi_{B_1}B_1-\boldsymbol\psi_{B_2}B_2),\\
 R&=\frac{2\pi}{k}
 (B_1\boldsymbol\psi_{B_1}+B_2\boldsymbol\psi_{B_2}
  -\boldsymbol\psi_{A_1}A_1-\boldsymbol\psi_{A_2}A_2).
\end{aligned}
$$
In particular $\operatorname{Tr}L=\operatorname{Tr}R$.

Use the first left basis vector and first two right basis vectors, with labels $0$ and $0,1$ respectively as in the scripts. The superscript is the row and subscript the column. Extract the ordered monomial
$$
 ((A_1)^0{}_0)^2(A_2)^0{}_1(B_2)^0{}_0
 (\boldsymbol\psi_{A_1})^1{}_0(\boldsymbol\psi_{A_2})^0{}_0 .
$$
The column $1$ of $A_2$ cannot pair with the row $0$ of its own dual in $L$, nor can the column $0$ of $A_1$ pair with row $1$ in $L$. Neither dual can contribute to a separate trace of $R$. The only term is therefore $-\operatorname{Tr}(A_1 R^2 B_2)$. The ordered factors $R^0{}_1 R^1{}_0$ use the $A_2$ dual first, giving a minus sign when reordered. The two signs cancel. The coefficient in the **projected** $Q_2\mathcal O$ is
$$
 \boxed{\displaystyle
   \frac{1}{16\pi^2}\frac{4\pi}{k}
       \left(\frac{2\pi}{k}\right)^2=\frac{\pi}{k^3}} .
$$
It survives at every $N\ge1,M\ge2$, in particular in ABJM at $N=M\ge2$. No extra free colour index occurs. For $N=M=1$ the input potential is identically zero. With the bare names of the conjugate fermions in place of the matched odd letters the entry acquires the ratio $(-i)^2/(-i)^3=i$. The source transport is still required in a separately fixed physical scheme.

The input here has $Q_0\mathcal O\ne0$ at equal ranks two and three, as checked in [abjm.log](abjm.log). This calculation gives an operator column and a control on its gauge projection. A lifting claim would require a tree cycle and a nonzero output modulo boundaries.
