# Open residues and the central measure

[Ordinary numerator (2)](ARMS.md#3-central-pair) · [Inner polarizations](residues.py) · [Cycle matrix](spider.py) · [Jacobian](../stage42/eft/PERIOD.md#2-inverse-and-jacobian)

## 1. Inner subtractions

Apply the [ordinary open pole prescription](../stage62/FORESTS.md#1-take-the-pole-on-open-indices). A proper subgraph retains its open residue divided by $\epsilon$. For an internal hat trace in a marked subgraph the lower Ward insertion also retains the finite part from $\hat g^m{}_m/\epsilon=-2$. Hold the exterior momenta fixed while taking a subgraph mean. An open hat slot is contracted only after gluing. Every term after the spinor identities has one pair of hats and no minus momentum. The hat pair contains a marked leaf, an incident sterile edge or one factor on each of two branches meeting at the variation. An integration avoiding the mark cannot close the pair. The two equal lines of the quadratic insertion occur together in any bridgeless subgraph containing either. Collapse the constant auxiliary propagator first. With these operations the cancellation of an open polynomial is preserved by each residue and by the lower insertion. Holomorphic derivatives cannot produce a second covariance.

All cycles pass through the operator. Split there. A connected tree piece has $v$ interaction vertices, $k$ attached spokes, $p$ other ports including external legs, $I=v-1+k$ inner lines and $l=k-1$ loops after identification. For a piece containing the potential,
$$
 3v+K-3=2(v-1)+k+p,\qquad I-2l=p-K+2 .
$$
For a piece away from the potential $I-2l=p-1$. A covariance lowers this degree by one. The only possible covariance is on the hatted pair. Pieces joined just at the root have independent loop variables and the [product subtraction](../stage62/TREES.md#1-open-the-root).

First discard a parallel pair only after applying the open operations. Two spokes from the operator to the same vertex have stationary plus momenta with the same voltage drop. Their determinant is zero. No variance can differentiate it. If both spokes enter the first subgraph touching their vertex, their inner determinant is already zero. If only one enters, the other becomes a self-line of the collapsed root and has zero mean. If neither enters they stay parallel, including when the vertex is collapsed by other lines, when both become self-lines. Apply this to the first merger of a pure branch, to a fermion input merger and to the two ghost-free arms of [§4](ARMS.md#4-remaining-ways-of-assigning-the-ghosts). This also handles the one-port pieces of positive loop order away from the centre. Such a piece has no exit except its attachment and contains two spokes at a common vertex.

In the remaining graph every arm has single spokes at distinct sites. The centre has one spoke, the other $K-1$ directions being arms or free central legs.

* **Centre included.** Each of those $K-1$ directions provides a port, so $I-2l\ge1$. A residue needs the inner variance and all spokes at included sites. The piece is the centre plus an initial segment of each arm, possibly empty. A proper piece leaves an exterior tail. On that tail every term using an inner variance retains the ordinary tip minor. After collapse the tail sees only one external momentum and all its plus means are parallel.
* **Centre excluded.** A divergence requires two ports and a variance. The piece is an interval of at least two sites with every spoke present. Its internal hats are those of the rails strictly between its end sites. If the interval stops before the tip the exterior tip minor again vanishes. If it reaches the tip, take the inner covariance of $\det(s,j_s)=-\hat s^2$ after restoring the common weights. The exit momentum $s$ is held fixed. The resulting marked dotted row is parallel to $s_+$. At the next site the spoke is parallel to this exit, since the two lines now join the same pair of vertices. Equation (1) leaves only the contraction with that spoke when the inner variance has been used. It is zero. If the entire arm was contracted, the central spoke is parallel to the exit and the last determinant in (2) is zero.

These arguments use generic nonzero momenta and undivided polynomials at a zero minor. After the first variance there is no further variance. An outer residue on a piece away from the centre would require at most one port. On a piece containing the centre the only reduction of the preceding port bound is through an arm now ending at the collapsed root. Following that arm inwards, the first pair of root lines still carries the determinant of parallel means just proved. Contracting one first leaves the other a self-line. Thus the same zero applies in every larger forest. No evaluated proper pole is used as a four-dimensional tensor before gluing.

## 2. Telescoping before the hat average

Use the [positive resistances](../stage42/eft/PERIOD.md#1-the-variables) $t_0$ on the central spoke, $t_j$ on a spoke of a fixed arm, $u_j$ on the rail inward from that site. Suppress the arm label and number sites outwards. On a site let $k=q_{t_j}$, $s=q_{u_j}$ and $p=s+k$, with $p$ the current on the next rail or the tip momentum. Only the plus currents in the following voltage equation are stationary. The hats remain independent loop variables. From [the ordinary recurrence](ARMS.md#2-from-a-tip-to-the-potential),
$$
\begin{aligned}
 t_{j-1}q_{t_{j-1},+}&=t_j k_+-u_j s_+,\\
 \det(k,j_s)&=\det(k,j_p)+\hat k^2,\qquad
 \det(s,j_s)=-\hat s^2,\\
 t_{j-1}\det(q_{t_{j-1}},j_s)
 &=t_j\det(k,j_p)+t_j\hat k^2+u_j\hat s^2 .
\end{aligned}
$$
At the first site the predecessor is the central spoke. At the last site $j_p=0$. Sum these identities over each arm, then add $t_0\hat q_0^2$ from the auxiliary graph. The bracket in (2) is
$$
 \hat q_0^2+\sum_{\substack{i\\\mathrm{arms}}}\det(q_0,j_{s_i})
 =\frac{1}{t_0}\sum_{\substack{e\\\mathrm{internal\ lines}}}t_e\hat q_e^2,
$$
where $t_e$ includes the rail resistances. This is an identity at fixed hat momenta. The coefficient of the central square is determined by the $F,Z$ insertion. Omitting it loses a rank-one term.

Use the $n$ rail hats as independent loop momenta. Return to the [network notation of Stage 62](../stage62/FORESTS.md#3-change-of-variables-on-the-full-path), where $K$ now denotes the cycle matrix, $B$ the rail incidence matrix and $U$ the first Symanzik polynomial. Before division by $t_0$ one has
$$
 K=\operatorname{diag}(u)+B^{\mathsf T}\operatorname{diag}(t)B,\qquad
 U=\det K.
$$
The external hats vanish. The Gaussian covariance $K^{-1}\otimes\hat g/2$ gives
$$
 \frac{\hat g^m{}_m}{2t_0}\operatorname{tr}(KK^{-1})
 =-\frac{n\epsilon}{t_0}.
$$

## 3. Scale and simplex

Use $t_0=\tau/\alpha_0$, the currents and positive $\nu_j$ of [Stage 42](../stage42/eft/PERIOD.md#1-the-variables). Each $d_{ij}$ in the inward order is $-\nu_{ij}\det(y_{AB}^{\rm red},p_i)$. The Jacobian is $U^2/\prod_{i,j}\nu_{ij}$. The remaining measure is consequently
$$
 -\frac{\alpha_0}{(4\pi)^{nd/2}}\,U(1)^\epsilon
 \int_0^\infty n\epsilon\,\tau^{n\epsilon-1}e^{-\tau\Delta(1)}\,d\tau
 =
 -\frac{\alpha_0}{(4\pi)^{nd/2}}\,
 U(1)^\epsilon\Gamma(1+n\epsilon)\Delta(1)^{-n\epsilon}.
$$
Here $U(1)$ and the stationary denominator exponent $\Delta(1)$ are evaluated at $\tau=1$. Take nonexceptional Euclidean external data first. Positivity, bounded stationary currents and the [simplex bounds](../stage42/eft/PERIOD.md#3-every-line-cut-including-the-central-spoke) give an integrable power of each boundary fraction for sufficiently small $|\epsilon|$ at fixed $n$. The constant term is $-\alpha_0/(16\pi^2)^n$. Extend the resulting local polynomial to exceptional momenta. This yields [the ordered coefficient](README.md#1-ordered-coefficient-in-paper-i), including arbitrary plus jets.
