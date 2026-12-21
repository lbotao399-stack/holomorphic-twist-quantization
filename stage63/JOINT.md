# Three odd legs and the Fierz defect

[Result](README.md) · [Script](joint.py) · [Tree orientations](chains.py) · [Source](../stage25/model.py)

## 1. The three arms

Use Stage 25 throughout this calculation. In the opened tree join the odd input and the two odd outputs to their unique common vertex. The outputs each include both the ghost and its barred gaugino evaluation. An odd edge is a ghost, spinor or mixed propagator. Ordinary vertices have zero or two such edges. For the action cut there is exactly one trivalent odd vertex, necessarily the common vertex. For an operator cut one arm carries an extra odd leaf from $E_{\mathfrak f}$, so that arm arrives at the common vertex as a vector. A quartic vector vertex cannot join the other two odd arms. Off this vertex the argument of [Stage 62 §2](../stage62/TREES.md#2-currents) eliminates quartics, including the input arm by §2 below. Every departure from an arm goes into a pure curvature subtree.

Keep the currents $P(q),L(r),E(q)$ of Stage 62 and all its missing-denominator conventions. Let $r,s$ be the momenta entering the common vertex from the first and second outputs. The momentum from the input is $-q$, $q=r+s$. Build each ordinary output arm inward. After stripping the products of $-i d_i$ the arriving ghost coefficient and spinor row are $1,iL(r)/2$ on the first arm and $1,iL(s)/2$ on the second. Reverse the order on the second arm, including the alternating colour vertex at each step. For an earlier operator cut the arriving vector instead is $iJ_r$ or $iJ_s$,
$$
 J_r=(0,j_r,-\hat r/2),\quad
 J_s=(0,j_s,-\hat s/2),\qquad
 \det(r,j_r)=-\hat r^2,\quad\det(s,j_s)=-\hat s^2 .
$$
Here $\det$ pairs plus components as in [Stage 62](../stage62/TREES.md). These normalized expressions are used only at nonzero minors. [The check](chains.py) multiplies the original rows without division.

## 2. The input arm

At the central end of the input propagator denote the $\bar c$ coefficient by $w$ and the spinor row by $X$. Let $u$ be the normalized hat test, and write the four blocks of $X$ in the order of Stage 25 as
$$
 X=(A u,\ B,\ u\hat{\not x},\ u\hat{\not y}).
$$
Here $x,y$ are hat vectors, $B$ is an arbitrary row. For the ghost the mixed propagator gives $w=1$, $X=i(u,0,0,0)$. For a barred input of momentum $p$ the spinor is the corresponding row of the physical numerator at $p$, so $w=0$, $A=-p_{+\dot a}$.

At an incoming vector merger put the input momentum $p$ first, the curvature momentum $k$ second, and suppress the branch scalar. The ghost vertex with $p_{\bar c}=-p$ contributes $i p\cdot P(k)w$. The outgoing spinor row is the sum of the spinor transport and the mixed line from this ghost coefficient. Direct matrix multiplication gives
$$
 \begin{aligned}
 w'&=i\det(p,k)w/2,\\
 A'&=i\det(p,k)A+i w',\\
 \frac{w'-iA'}{2}&=i\det(p,k)\frac{w-iA}{2}.
 \end{aligned}
$$
Indeed $C_d\gamma(P(k))$ couples only the first and dotted blocks. The two outgoing dotted blocks have one hat letter, either from those incoming or from the new propagator acting on the first block. The second block can contain minus momenta or two letters. It disappears from the central sum in §3. Reversing the merger reverses colour. This proves closure under arbitrary such attachments.

If the input arm itself contains the operator cut, the spinor merger joins $X$ to $E(k)$ with a possible earlier marked-leaf momentum in its first hat letter. Its outgoing vector has zero plus block. This block could only couple $Au$ to a dotted block with a single hat letter, whose bilinear with $u$ vanishes. The alternative mixed edge from the cut branch to a ghost also has one hat letter between tests. Subsequent vector transport preserves the zero plus block by [Stage 62 (1)](../stage62/TREES.md#2-currents). At the common vertex a vector of this form between $L(r)$ and $L(s)$ vanishes. A minus component needs a first spinor block, and the hat vertex between the dotted blocks has $u\Gamma^m u^{\mathsf T}=0$. The two output arms cannot fill the antighost slot of a ghost vertex. This also proves that these marked input-arm histories have zero projection individually.

## 3. Signs and contraction at the common vertex

Order the colour slots first output, input, second output. Place the cut before the odd input, as required by the odd Leibniz rule for $E_{\mathfrak f}$ and the action cut on the left. One way to check the signs is to prefix both odd insertions by separate odd parameters. Reading their coefficient in that order introduces an overall minus from passing the second parameter through the first insertion. A marked first arm in the ordered colour tensor carries its cut parameter before its first output. The vertex order in the two terms below is input, marked arm, other output. This gives one colour transposition and one odd transposition. For the marked second arm the colour permutation is cyclic and the two odd transpositions cancel. Both contributions thus have the same sign. For the action cut the odd parameter of the vertex precedes the first output. Reordering the input parameter past that output cancels the initial minus. The six placements of the three spinors have compensating colour and odd signs, leaving three terms after the factor $1/2$.

Write the two dotted components of $s$ as $s_{+\dot+},s_{+\dot-}$. For the mark on the first arm the two surviving vertices give
$$
\begin{aligned}
 &-i\left[i(q\cdot J_r)w+
 X C_d\gamma(J_r)\big(iL(s)/2\big)^{\mathsf T}\right]\\
 &=\frac{w-iA}{2}\det(j_r,s)
   +\left(\frac{iA}{4}-\frac w2\right)\hat r\cdot\hat s
   +\frac14\hat r\cdot(s_{+\dot+}y-s_{+\dot-}x).
 \tag{1}
\end{aligned}
$$
Use $r\cdot J_r=0$ here. The second arm exchanges $r,s$. For the action cut the three equal-weight placements are read from
$$
 -\frac{i}{2}F_{IJK}(C_d\gamma^M)^{\alpha\beta}\Lambda^I_\alpha
    (\Xi^{\mathsf T}C_d\gamma_M\Lambda^J)\Lambda^K_\beta,\qquad
 \Xi^{\mathsf T}=-(u,0,0,0).
$$
Insert $iL(r)/2,X,iL(s)/2$ in all six orders. The term with the variation of the vector between the two output rows acting on $X$ vanishes. In the other two terms the $B$ contributions are opposite multiples of $\det(r,s)$, separately for the physical and hat parts. Multiplying the remaining blocks gives
$$
 \frac{iA}{2}\hat r\cdot\hat s
 -\frac14\left[\hat r\cdot(s_{+\dot+}y-s_{+\dot-}x)
             +\hat s\cdot(r_{+\dot+}y-r_{+\dot-}x)\right].
 \tag{2}
$$
[The literal contraction](joint.py) uses the physical and hat arrays of `delta0()` separately. For a ghost, (1) gives $\det(j_r,s)-3\hat r\cdot\hat s/4$ and (2) gives $-\hat r\cdot\hat s/2$. Dropping the latter changes the answer off shell.

Adding both copies of (1) and (2) yields
$$
 \frac{w-iA}{2}
 \big(\det(j_r,s)+\det(j_s,r)-2\hat r\cdot\hat s\big).
 \tag{3}
$$
This proves the factor of $1$ for a ghost, $i p_{+\dot a}/2$ for the physical input in Stage 25 and the merger determinant of §2 for any input arm. It uses both terms of the mixed propagator at the original source. Under the [frame change](../stage44/FRAME.md), a physical input gives $-i p_{+\dot a}/2$ in place of the Paper I ghost.

## 4. Restore the ordered path

Take an unmerged input at $j$. Use $r=r_j$, $s=-r_{j+1}$ so that $\det(r,s)=d_j$. The reversed arm has rails $-r_{i+1}$ and minors $-d_i$. Each minus sign is compensated in the prefactor by reversing its colour vertex. Expand $j_r,j_s$ by [the two-term recurrence](../stage62/TREES.md#3-a-marked-prefix-of-the-path). The component of $j_r$ along $r$ gives the sum of the increments of (3) there with $i<j$, multiplied by $d_j$. The component of $j_s$ along $s$ gives the part strictly beyond the two adjoining rails, with the reversal sign canceled by $\det(s,r)=-d_j$. The two transverse terms and the last term of (3) here give exactly
$$
 -\hat r_j^2\frac{\det(r_{j+1},r_{j-1})}{d_{j-1}}
 -\hat r_{j+1}^2\frac{\det(r_{j+2},r_j)}{d_{j+1}}
 +2\hat r_j\cdot\hat r_{j+1},
$$
omitting terms outside the path. Multiplication by $(-i)^n\prod_{i\ne j}d_i$ gives [Stage 62 (4)](../stage62/TREES.md#3-a-marked-prefix-of-the-path) times the input factor. If an arm is empty its marked vector is zero. The identities remain polynomial at all zero minors.

## 5. Subtraction before projection

Use the bridgeless subsets of the same scalar denominator tree. The fixed-momentum cancellation of $B$ at the central action vertex is valid for an arbitrary incoming row and removes its entire coefficient before a loop average. The other terms of (1) and (2) have only plus factors and a single hat pair. The two hats of (2) are on **different** arms. No proper subgraph avoiding that vertex can close the pair, since removing the vertex leaves independent loop variables on the different arms after separating the root. For (1) a hat always comes from the original mark. No subgraph avoiding it can close an internal hat cycle either. An open pair is retained until gluing, as in [Stage 62 §1](../stage62/FORESTS.md#1-take-the-pole-on-open-indices).

Thus for each possible first pole, an open residue and an internal-trace lower insertion act on the sum by the same linear residue operation. This also applies to the leading and mass terms of a possible one-port subtraction. No dimension-dependent coefficient is present before this trace. The merged determinant from §2 kills the one-port term on its parallel plus means. The two-port term needs an inner variance. For an unbranched tree the sole possible intervals and their outer zeroes are exactly [Stage 62 §2](../stage62/FORESTS.md#2-proper-subgraphs). For a branched tree the parallel lines retain their determinant under every nested contraction, or leave a zero-mean self-line. Induction on the first contracted subset removes every proper subtraction. Only the [full-scale integral](../stage62/FORESTS.md#4-dimensional-trace-and-finite-coefficient) remains.

The root selection used here is the maximal symbol of the composite variation. The dotted spinor also has $\Delta_{\rm can}-J_L+\mathrm{gh}-j_R=1$. Its additional mixed bar-hat variation has a single hat letter on the external test and vanishes. The ordinary gauge variation belongs to the tree stratum. Hence the [one-output and spectator bounds](../stage62/TREES.md#1-open-the-root) apply unchanged to the extra connections and the nonlinear part of the operator cut.
