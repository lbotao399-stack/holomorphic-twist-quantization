# Coupling degree from the matter lines

[Ordinary operator](README.md) · [Unreduced count test](selection.py) · [Physical source transfer](../stage43/OPERATORS.md)

## 1. Two jet weights

Use the sterile continuation of [Stage 26](../stage26/chiral/smodel.py), with its two-ended auxiliary lines. Use the massless quadratic part. Each monomial of $W,\bar W$ is a separate interaction, with its coefficient of dimension $3-K$ at degree $K$. Take $K\ge2$. A linear term contains just one auxiliary leg and cannot enter a bridgeless positive-loop graph. A field-independent constant gives no component vertex. The projection keeps completed letters with symmetric plus jets, including the two [linear tests for the ghost](../stage63/README.md). The discussion concerns polynomial scalar potentials and the canonical kinetic terms. For higher derivative vertices use the [different degree count](../stage43/EXTENSIONS.md#3-all-degrees-in-the-kinetic-function).

On a connected term of $s_n$, denote by $r$ the number of touched input letters, by $j$ the number of outputs from this term alone and by $k,k'$ the total counts of plus derivatives, before and after. Count the dotted gaugino as one ghost derivative. Write $p$ for the power of $g$, $v$ for the number of potential vertices. Let $H,B$ be the sums of the valences of the $W,\bar W$ vertices respectively. Their total coupling dimension is $3v-H-B$. A gauge quartic uses two powers of $g$. A nonlinear part of a covariant derivative or curvature uses one for each additional connection.

Unfold graph subtractions, including lower Ward insertions. A graph with the root and $V$ other vertices at loop number $n$ has $n+V$ internal lines. Subtracting two incidences per line from the sum of valences gives
$$
 j=r-2n+p+H+B-2v . \tag{1}
$$
A bivalent defect, mixed ghost line or two-ended auxiliary changes neither side. For the ordinary degree-zero insertion without a variation the same formula holds. For a linear source with its own specified finite counterterm the corresponding statement uses its actual valence and loop order.

For clarity use $d=1$ for a Ward variation and $d=0$ for an unvaried insertion in this count only. Let $\Delta_{\rm can}$ be the field dimension, $J_L$ the left spin weight and $\mathrm{gh}$ field ghost number. The [two rows of Paper I](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L159-L175) read
$$
\begin{array}{c|ccccc|c}
 &\mathfrak c&\widetilde f&\bar\phi&\widetilde\psi_+&\partial_{+\dot a}&\text{increment including couplings}\\ \hline
 \Delta_{\rm can}-J_L+\mathrm{gh}&1&1&1&1&1/2&d\\
 2\Delta_{\rm can}-4J_L+3\mathrm{gh}&3&0&2&1&0&3d
\end{array}
$$
For a term with $l$ rigid ghosts the shifts before including the ghosts are $(l/2,-l/2,d-l)$. These give both rows for each $l$. If $w$ is the second weight of a word, the two equations are
$$
\begin{aligned}
 j+\frac{k'}2+3v-H-B &= r+\frac k2+d ,\\
 w_{\rm out}-w_{\rm in}&=3d-2(3v-H-B),\\
 k'-k&=2(d+2n-p-v). \tag{2}
\end{aligned}
$$
Write $k_{\max}$ for the largest number of plus derivatives on one input letter. Its symmetric dotted indices form spin $k_{\max}/2$. All the other inputs together have spin at most $(k-k_{\max})/2$. Thus $k'\ge 2k_{\max}-k$ and $k'\ge0$, giving the finite upper bound
$$
 p+v\le 2n+d+\min\big(\lfloor k/2\rfloor,k-k_{\max}\big).
$$
With a single output the stronger inequality $k'\le k$ follows because its spin is $k'/2$.

## 2. Exact incidence equality

For an input or output word denote the multiplicities of $\mathfrak c,\widetilde f,\bar\phi,\widetilde\psi_+$ by $N_c,N_f,N_{\bar\phi},N_\psi$. The matter incidence difference is $M=N_\psi-N_{\bar\phi}$. Assign the physical chiral fields one orientation and the barred fields the other. Duals have opposite orientations. The sterile partner has the opposite orientation to the physical chiral field in the mixed kinetic pairing. Each propagator pairs opposite slots, and every interaction other than a potential has either zero matter slots or one of each. This includes both terms of the sterile breaking and the differentiated-source vertices of the specified symbol. Consequently
$$
 M_{\rm out}-M_{\rm in}=H-B,\qquad
 w=3(N_c+N_{\bar\phi})+M .
$$
This is a count on individual contractions. It requires no conserved $R$ current. Equations (1) and (2) imply
$$
 (N_c+N_{\bar\phi})_{\rm in}+(N_f+N_\psi)_{\rm out}
 =r-2n+p-d+\frac{2H}{3}. \tag{3}
$$

Open the root, keeping its individual matter ends separate. In the subgraph of matter lines let $C$ count connected components containing matter and let $\ell$ count their independent cycles. Include the matter ports as leaves. An unbranched loop with no ports contributes one to each. A two-ended matter vertex contributes zero to the sum of valence minus two. An individual matter leaf contributes $-1$, so Euler's identity gives
$$
 (N_{\bar\phi}+N_\psi)_{\rm in}+(N_{\bar\phi}+N_\psi)_{\rm out}
 = H+B-2v+2(C-\ell).
$$
Combining with the incidence difference gives
$$
 N_{\bar\phi,{\rm in}}+N_{\psi,{\rm out}}=H-v+C-\ell,\qquad
 N_{\psi,{\rm in}}+N_{\bar\phi,{\rm out}}=B-v+C-\ell .
$$
Subtract the first equality from (3). The result is
$$
\boxed{\displaystyle
 p+v=n+d-1+N_{c,{\rm in}}+N_{f,{\rm out}}+C+
        (n+1-r-\ell)+\frac{H}{3}.} \tag{4}
$$
All terms following $n+d-1$ are nonnegative. Indeed after splitting the root into $r$ tagged inputs, a connected contribution loses $r-1$ cycles. The matter subgraph uses at most the remaining $n+1-r$. Explicitly if opening leaves $b$ bulk pieces and $s$ incidences, their cycle sum is $n-s+b$. The incidence graph joining the $r$ slots to the $b$ pieces is connected, hence $s\ge r+b-1$. This also treats the two-line curvature defect. Disconnected products at the root cancel by the [pole product and lower insertion](../stage62/TREES.md#1-open-the-root). Self-contractions at the insertion are massless tadpoles. In particular $r\le n+1$ and $H$ must be divisible by three.

## 3. Saturation for a variation

Let $n\ge1$, $d=1$, $p+v\le n+1$. Then $k'-k\ge2n$, so $j\ge2$. A constant has no derivatives and a single output violates the dotted spin inequality. If $C=0$, there is no potential, and (1) gives $2\le j=r-2n+p\le2$. Hence $p=n+1$, $r=n+1$.

With $C\ge1$, (4) forces
$$
 p+v=n+1,\qquad C=1,\quad H=N_{c,{\rm in}}=N_{f,{\rm out}}=0,\quad
 r+\ell=n+1 .
$$
A single matter component with no potential is a path or a circle. For a circle $r=n$ would give $j=1$, already excluded. For a path $r=n+1$ and there are precisely two matter ends, one of each orientation.

If there are potentials they are all barred. Two vertices of this type cannot lie in one matter component. Along the putative path between them every intermediate two-ended vertex preserves orientation, but the endpoint slots both have the same orientation. The same argument forbids return to one barred vertex. Thus there is exactly one potential, $\ell=0$, $r=n+1$, $p=n$ and $j=K-1$. Its only input matter ends are fermions, and its only output matter ends are barred scalars. If $N_{\psi,{\rm in}}=h+1$, then $N_{\bar\phi,{\rm out}}=K-1-h$ and $N_{c,{\rm out}}=h$. This proves precisely the input lists in [the operator table](README.md#1-exhaustion). Every coefficient at this degree adds $2n$ derivatives.

## 4. Saturation without a variation

At $d=0$, $p+v\le n$, again $k'-k\ge2n$ and $j\ge2$. Without a potential, $j=r-2n+p\le1$. With a potential the previous argument gives one barred vertex, $p=n-1$, $r=n+1$, $j=K-2$ and $N_{\psi,{\rm in}}=N_{c,{\rm out}}+2$. For $K\le3$ the count already gives zero. Otherwise at least two fermion arms have no ghost. With no mark there must be exactly two, and they meet at the dotted Yukawa vertex. If an incoming spoke has merged, a parallel minor kills it. If not, the two central spokes themselves have parallel means. Neither a minus momentum nor a variance is available, by the [unmarked contractions](../stage68/ARMS.md#4-remaining-ways-of-assigning-the-ghosts). The proper subtractions preserve the determinant as in [Stage 68](../stage68/FORESTS.md#1-inner-subtractions).

Thus these projected ordinary unmarked graphs have no positive-loop local coefficient through degree $n$. This does not constrain independently specified finite redefinitions on the source space. Unprojected operator corrections can contribute to a projected physical matrix after further composition.
