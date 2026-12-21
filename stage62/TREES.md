# From ordinary vertices to the hatted quadratic form

[Answer](README.md) · [Source matrices](vertices.py) · [Tree evaluator](trees.py) · [Forests](FORESTS.md)

## 1. Open the root

Use the weight $e^{S/\hbar}$, the trace metric, $F_{IJK}=\operatorname{tr}(t_I[t_J,t_K])$ and the [Stage 44 cut prescriptions](../stage44/FORESTS.md#1-untwisted-action-and-cut-vertices). Omitting the common power of $g$, the letters and the operator cut are
$$
\begin{aligned}
 \mathfrak f&=\lambda^{\ddagger-}+\frac i2
 \left(\partial_{+\dot+}V_{+\dot-}-\partial_{+\dot-}V_{+\dot+}
                      +g[V_{+\dot+},V_{+\dot-}]\right),\\
 E_{\mathfrak f}&=-\Gamma^m\hat\nabla_m\lambda_+ .
\end{aligned}
$$
A polarized symbol is the nested graded commutator with multiplication by each tagged input, evaluated at $1$. It removes untouched inputs. Separating the root lines in a connected contribution gives the loop count
$$
 n=\#\{\text{cycles after opening}\}+\#\{\text{root incidences}\}-1+
 \sum_{\substack{v\\\mathrm{bulk\ vertices}}}m_v ,
$$
where $m_v$ is an explicit loop order. For pieces meeting only at the root use the [opening identity](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L16-L44). Indeed pole projection on independent Laurent tensors $A,B$ gives
$$
 -\operatorname{pole}(AB-(\operatorname{pole}A)B-A(\operatorname{pole}B))
 =(\operatorname{pole}A)(\operatorname{pole}B).
$$
Induct on the proper subgraphs of each piece. After the lower Ward insertion has been subtracted the marked remainder vanishes against the regular spectator product. Jet derivatives across such pieces expand by the finite Leibniz rule. For $n+1$ touched slots equality forces one incidence in each, a tree after opening, and $m_v=0$.

Here is the extra selection at this projection. The maximal symbol is a derivation in each slot by the commutator definition. The nonlinear curvature or any additional connection leaves a spectator. For a one-output coefficient let $\Delta_{\rm can},J_L,j_R,\mathrm{gh}$ be canonical dimension, left spin weight, right spin and field ghost number. On a jet,
$$
 \Delta_{\rm can}-J_L+\mathrm{gh}-j_R\ge0,\qquad
 \Delta_{\rm can}-J_L+\mathrm{gh}-j_R=1
 \quad\text{on each linear completed plus jet}.
$$
The operation raises $\Delta_{\rm can}-J_L+\mathrm{gh}$ by one, and the output spin cannot exceed the sum of the input spins. With one arbitrary input and $n$ completed inputs a single tested output requires $1\ge n+1$. Two spectators require a vacuum row, zero by massless scaling. This is the [single-output bound](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L178-L206).

One can also see directly why the quadratic term $-\Gamma^m[\hat V_m,\lambda_+]$ in the cut cannot add a graph. Opening both of its incidences at order $n$ separates two tree components if all other roots are linear. A component without an output is scaleless. With one output on each, the component carrying the $\lambda_+$ incidence ends on a gaugino. A lone ghost output needs a dual ghost vertex in the same component by ghost flow. The other component contains the hat vector. In the spinor component all additional inputs propagate as $V_-$, and the total momentum leaving it has no hats. At the final cubic vertex the $\lambda_+$ component of both spinor currents vanishes, while $V_-$ couples $\lambda_+$ to a barred component. The one-line projection of $\lambda_+$ onto the external barred field also vanishes. The matrices below give these zeroes before the Gaussian shift. Further nonlinearities in the unmarked slots obey the preceding product rule.

For the bulk cut $\Delta_0$ the odd-edge subgraph would have a trivalent gaugino vertex and only one odd endpoint. Every ordinary odd vertex, including the ghost dual and the quadratic mixing, has degree two in this subgraph. A tree with one trivalent odd vertex needs at least three endpoints. The $\lambda^{\ddagger-}$ closure cut is zero by [the component identity](../stage44/FORESTS.md#1-untwisted-action-and-cut-vertices). Thus the only insertion is one linear $E_{\mathfrak f}$. There is no matter in this calculation.

## 2. Currents

Use $b=(1,0),c=(0,1)$ on the plus plane, with external minus and hat components zero. For any $p,q$ write $\det(p,q)=p_{+\dot+}q_{+\dot-}-p_{+\dot-}q_{+\dot+}$. In the order $V_+,V_-,\hat V$ the inverse of the free numerator in this spinor frame gives
$$
 p\cdot(0,j,h)=-\tfrac12\det(p,j)+\hat p\cdot h .
$$
Write $\hat{\not p}=\hat p_m\Gamma^m$, with $\Gamma^m\Gamma^l+\Gamma^l\Gamma^m=-2\hat g^{ml}$. The external test has unit norm, its one-letter and two-letter antisymmetric bilinears vanish. For the ordered spinor $(\lambda_+,\lambda_-,\bar\lambda_{\dot+},\bar\lambda_{\dot-})$ use the [linear rows](vertices.py#L44-L85)
$$
\begin{aligned}
 P(q)&=(0,-q_+,0),\\
 L(r)&=(0,-i\hat{\not r},r_{+\dot+},r_{+\dot-}),\\
 E(q)&=i\hat{\not q}L(q).
\end{aligned}
$$
These are respectively the ordinary spoke after vector propagation, the positive first spinor row propagated at $-r$, and the cut after propagation at $q$. Matrix multiplication on the hat test is from the left as displayed. The outgoing barred gaugino is evaluated as $i b_{+\dot a}c_{\rm gh}/2$ with $c_{\rm gh}$ the Stage 25 ghost, giving the initial row $iL(b)/2$.

Strip a factor $F_{IJK}$ at a vertex with entries left, spoke, right. The two fermion placements cancel $1/2$ by colour antisymmetry and odd permutation. At the site where the marked spoke joins the left spinor, moving the marked fermion past the left leg reverses the colour sign. Along a spinor line, reversing the Wick pair reverses the propagator momentum as well. Thus the direction left to right uses the following matrices. Denote the colour-stripped gaugino vertex contracted with $V$ by $C_d\gamma(V)$, and the positive first row by $(1,0,0,0)$. Direct multiplication gives
$$
 L(r)C_d\gamma(P(q))=-i\det(r,q)(1,0,0,0).
$$
The next spinor propagator therefore produces $-i\det(r,q)L(r-q)$. For a ghost on the left the $\bar c\,V c$ vertex gives $-i\det(r,q)/2$. The mixed line is the combined $c\,\Lambda$ propagator $i(1,0,0,0)$ in numerator units by [the Clifford square](../stage44/FORESTS.md#1-untwisted-action-and-cut-vertices). In the order $\Lambda,c$ it has the opposite sign. Acting on $iL(r)C_d\gamma(P(q))/2$ gives the other $-i\det(r,q)/2$. The ghost and the $iL/2$ coefficient are therefore transported with the same total weight if initialized with unit coefficients.

For momenta $r,-q,q-r$ the six permutations of the cubic vector vertex give the propagated row for polarizations $v,w$,
$$
 -i\left(((2r-q)\cdot w)v+((2q-r)\cdot v)w-(v\cdot w)(r+q)\right).
 \tag{1}
$$
There is a unique path between the outputs. At an off-path merger use $r=-p,v=P(p),w=P(q)$ in (1). The output is $i\det(p,q)P(p+q)$. If the left incoming current is marked,
$$
 E(p)C_d\gamma(P(q))=\det(p,q)\hat{\not p}(1,0,0,0).
$$
For a right mark interchange $p,q$ and reverse colour. The sum after propagation at $p+q$ is $i\det(p,q)E(p+q)$. Each placement separately contains the same determinant. Induction now reduces every branch. At any quartic gauge vertex oriented toward the vector end, at least two incoming vectors are of type $(0,j,0)$ and the third is of type $(0,j,h)$. Every contraction of an incoming pair is zero. A marked fermion line must already have converted to a vector before reaching this vertex.

## 3. A marked prefix of the path

For $n+1$ single spokes define $r_0=b$, $r_{i+1}=r_i-q_i$, $r_{n+1}=-c$ and $d_i=\det(r_i,q_i)=\det(r_{i+1},r_i)$. For a merged branch use its total momentum and retain its scalar factors from §2. The ordinary spinor prefix through site $i-1$ has factor $(-i)^i\prod_{k<i}d_k$. Strip $(-i)^{i-1}\prod_{k<i}d_k$ from the sum with exactly one mark before $i$, and write the remaining vector $J_i=(0,j_i,h_i)$, initially zero. The formulas with division are identities over the fraction field. The stripped factor is put back before any specialization.

With $r=r_i,q=q_i$ the existing mark is transported by (1),
$$
 -i\big(d_i J_i+((2q-r)\cdot J_i)P(q)\big).
$$
For the new mark the $iL(r)/2$ and $E(q)$ contraction, with the vector metric applied, is
$$
 \left(0,(\hat r\cdot\hat q)q_+-\hat q^2 r_+,\tfrac12 d_i\hat q\right).
 \tag{2}
$$
For example the $\lambda_-$ component of $E(q)$ is $-\hat q^2$ on the test. The two barred components of $E(q)$ and the $\lambda_-$ component of $L(r)$ give $\hat r\cdot\hat q$. For a hat vector the only nonzero block between these rows joins the two barred components and gives $d_i\hat q/2$. No spinor has two uncontracted hat words at a vertex. After projection only zero or two Clifford letters occur. The skew matrices in [vertices.py](vertices.py) verify their coefficients in two independent directions. The trace $\hat g^m{}_m$ is evaluated dimensionally in [the integral](FORESTS.md), never as two.

Both rows are transverse to $r-q$ if $r\cdot J_i=0$, using $(r-q)\cdot P(q)=d_i/2$. Thus
$$
 h_{i+1}=h_i+\hat q_i/2=-\hat r_{i+1}/2,\qquad
 \det(r_i,j_i)=-\hat r_i^2 .
$$
The two-dimensional identity $d_i j_i=\det(r_i,j_i)q_{i,+}-\det(q_i,j_i)r_{i,+}$ gives
$$
 j_{i+1}=
 \frac{-(\det(q_i,j_i)+\hat q_i^2) r_{i+1,+}-\hat r_{i+1}^2 q_{i,+}}{d_i}.
$$
Resolve $j_i$ along $r_{i,+},r_{i-1,+}$. The second coefficient is $-\hat r_i^2/d_{i-1}$. The first obeys
$$
 \frac{\det(j_{i+1},r_i)}{d_i}-
 \frac{\det(j_i,r_{i-1})}{d_{i-1}}=
 \frac{2\hat r_i\cdot\hat r_{i+1}}{d_i}
 -\frac{\hat r_i^2\det(r_{i+1},r_{i-1})}{d_i d_{i-1}} .
 \tag{3}
$$
At $i=0$ omit terms with index $-1$. At the right endpoint $j_{n+1}=-c\det(j_{n+1},r_n)/d_n$, $h_{n+1}=0$. A unit curvature $V_+=(2,0)$ reads $\det(j_{n+1},r_n)/d_n$ and a longitudinal $V_+=(0,1)$ reads zero.

For the terminal antifield the ordinary last spoke contributes $i\det(q_n,j_n)$ through the curvature vertex. Restoring the prefix factor gives $-\det(q_n,j_n)$ in units of $(-i)^n\prod_{k<n}d_k$. A marked last spoke contributes $-\hat q_n^2$ through $-[c,\lambda_-]\lambda^{\ddagger-}$. The ordinary ghost coefficient includes the direct ghost and every conversion from $iL/2$ in §2. For an earlier mark the last branch has no odd edge and cannot enter the ghost dual. In the other placement at this dual, the marked branch would end on its ghost slot. The mixed line replaces the last propagator. Before this line the branch carries a single $\hat{\not p}$ in the first spinor row by §2, which vanishes between the external tests. Consequently the dual coefficient is exactly that obtained from $j_{n+1}$. [The evaluator](trees.py) keeps the two terminal tensors and every mixing position separate.

Restoring the prefix and summing (3) gives the polynomial
$$
 (-i)^n\prod_{i=0}^n d_i
 \left[
 -\sum_{\substack{1\le i\le n\\\mathrm{rails}}}
 \frac{\hat r_i^2\det(r_{i+1},r_{i-1})}{d_i d_{i-1}}
 +2\sum_{\substack{1\le i<n\\\mathrm{adjacent\ rails}}}
 \frac{\hat r_i\cdot\hat r_{i+1}}{d_i}
 \right].
 \tag{4}
$$
Every denominator cancels. In particular zero minors are allowed. For $n=2$ and $q_{0,+}=(x,y)$, $q_{1,+}=(z,w)$ this gives
$$
 w(1-x-z)\hat q_0^2+y(1-x-z)\hat q_1^2+yz\hat q_2^2.
$$
The forward trace in this case introduces the minus sign in [Stage 44 §3](../stage44/FORESTS.md#3-summing-before-integration).
