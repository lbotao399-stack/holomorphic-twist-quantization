# A hatted cut in three dimensions, at every loop order

[Regulator](BMHV.md) · [Two-loop coefficients](cuts.py) · [Output](cuts.log) · [Colour and physical representatives](ABJM.md)

Take the reduced inverse of [BMHV §4](BMHV.md#4-the-reduced-prescription). The vertices have superfield products and holomorphic derivatives only. The source is a bottom word with holomorphic jets. In particular only derivatives in $z$ are attached to contracted letters. Work with the [three-dimensional units and edge order](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/161510fc9cf27b8c80154e87cbb3b6e01074f167/papers/unified/sections/s13_three.tex#L134-L182). The following calculates the dimensionally regulated line defect, including its absolute two-loop normalization.

## 1. One real direction left in position space

Use $u$ for physical time and $t_f>0$ for the Schwinger parameter of an oriented edge $f$. The exterior differences are $\beta_f=d\bar z_{\rm head}-d\bar z_{\rm tail}$ and $\alpha_f=du_{\rm head}-du_{\rm tail}$. The volume for the difference is $\beta_f\wedge\alpha_f$ with $dz/(2\pi i)$ in the orientation giving unit delta. At each vertex $v$, let $\lambda_v$ be the holomorphic derivative on the surviving output, with the root value minus the sum at the integrated vertices. On an edge $f$ let $y_f$ be the stationary value of $i p_{f,z}$. With $B$ the vertex by edge matrix, outgoing plus and incoming minus, and $C$ an integral basis of fundamental cycles as columns, the equations are
$$
 By=\lambda,\qquad C^{\mathsf T}\operatorname{diag}(t)y=0.
$$
The paired derivative at the tail gives $-y_f$ and at the head $+y_f$. No fluctuation of $p_z$ can contract with any other $p_z$, real component or hatted component. The voltage equation says $t_fy_f$ is a difference of vertex potentials. For real injections the current on any edge is bounded by the sum of absolute injections. Cut the graph at an intermediate value of the two endpoint potentials. Every crossing current has the same sign. Use the real and imaginary parts separately for complex data.

In ordinary Fourier measure the one-form numerator, including the volume normalization, is
$$
 \pi(i p_{f,u}\beta_f-4i p_{f,z}\alpha_f).
$$
In fact applying $d'$ gives $\pi\bar p_f^2\beta_f\wedge\alpha_f$. Equivalently the propagated one-form in position space at $\epsilon=0$ is
$$
 \frac{2\bar z\,du-u\,d\bar z}{4(u^2+|z|^2)^{3/2}},
$$
by differentiating $1/(4\pi\sqrt{u^2+|z|^2})$. The factor two is necessary for closure at nonzero distance.

Transform the real components of the Gaussian to vertex positions, holding the root fixed. The scalar factor on the real direction on edge $f$ is $e^{-(u_{\rm head}-u_{\rm tail})^2/(4t_f)}/\sqrt{4\pi t_f}$. Differentiation replaces $i p_{f,u}$ by
$$
 r_f=-\frac{u_{\rm head}-u_{\rm tail}}{2t_f}.
$$
This replacement holds **simultaneously** on different edges, since each derivative acts on its own independent Gaussian before the vertex integral. It would fail if the same edge were differentiated twice without the second-derivative term. Put $\omega_f=r_f\beta_f-4y_f\alpha_f$. Both $t_fr_f$ and $t_fy_f$ are now exact differences. They give a single vector on the vertex exterior variables by
$$
 \iota(\beta_f)=-4t_fy_f,\qquad \iota(\alpha_f)=-t_fr_f .
$$
Hence $\iota\omega_f=0$ and $\iota(\beta_f\wedge\alpha_f)=t_f\omega_f$ pointwise before real averaging.

## 2. Selection and convergence

Write $v,e,n=e-v+1$ for the vertices, lines and loops of a connected graph. At most $2(v-1)$ independent form differences occur. A nonzero uncut subgraph satisfies $e\le 2(v-1)-1$, by the preceding annihilator. If all its differences vanish then its ordinary numerators vanish as well. Thus $e\ge2n+1$ for every connected uncut subgraph with at least one line. Self-lines vanish.

For an overall cut the required number of forms is $e+1\le2(v-1)$, giving $e\ge2n+1$. At most $v-2$ of the ordinary one-forms can supply $\beta$ since the cut supplies one. At least $n$ ordinary factors must therefore be holomorphic momenta. With $m$ extra holomorphic derivatives, locality demands momentum degree at least $n+m$. The overall degree at $\epsilon=0$ is
$$
 3n-2e+(e-1)+2+m=3n+1-e+m .
$$
Subtract the lower local insertions first, as in [BMHV §2](BMHV.md#2-ward-insertion-and-comparison). A lower saturated insertion replaces exactly its required holomorphic powers by the same number of derivatives, so the bound persists in the recursion. Consequently a new local term requires
$$
 e=2n+1,\qquad v=n+2 .
$$
All $2(v-1)$ difference directions are saturated. The source has no form slot and all outputs are bottom components. In the bulk the output is the common exterior top component. Exactly $n$ real factors and $n$ holomorphic factors remain. No derivative of a real test can enter this degree. The real Gaussian is centred for this coefficient, so odd $n$ gives zero.

Order the edges starting at zero. Let $N_f$ be $(-1)^f$ times the coefficient of the ordered vertex volumes when edge $f$ is replaced by $\beta_f\wedge\alpha_f$ and all other edges use $\omega$. The sign moves the cut through the preceding odd pairings. Inserting two cuts gives exterior degree one too high. Apply $\iota$ to this zero product. Only the two cuts contribute and
$$
 t_gN_f=t_fN_g .
$$
In particular, for any proper subset of lines, choose the cut outside it. The uncut bound holds on the subset. Replacing a proper saturated subgraph by its lower local term in an already saturated cut graph would leave the **uncut** quotient with $e-e'=2(n-n')$. Its ordinary numerator is zero whenever at least one line remains.

Here is a bound uniform at nested parameter faces. Write
$$
 M=C^{\mathsf T}\operatorname{diag}(t)C,\quad U=\det M,\quad
 R=C M^{-1}C^{\mathsf T}.
$$
Gaussian averaging at zero external real momenta gives
$$
 \langle r_f r_g\rangle=\tfrac12(\delta_{fg}/t_f-R_{fg}).
$$
Indeed $\operatorname{diag}(\sqrt t)R\operatorname{diag}(\sqrt t)$ projects orthogonally to the weighted cycle space and the centred vertex differences span the complement. The moments of $r_f\sqrt{t_f}$ are uniformly bounded. In particular on distinct edges the real pair weight is $-R_{fg}/2$.

Fix the largest parameter to one and choose its line as cut. In any ordered sector, dilate a connected prefix of $e'$ proper lines and $v'$ vertices by a common factor going to zero. The tree expansion of $U$ has minimal power $n'=e'-v'+1$, achieved simultaneously for all prefixes by the greedy spanning tree. Each term of the exterior product has at most $v'-1$ real numerators in the prefix. Including the measure, the power **before** subtracting one for the radial differential is bounded below at $\epsilon=0$ by
$$
 e'-\tfrac32n'-\tfrac12(v'-1)=\tfrac12(e'-2n')\ge\tfrac12 .
$$
For disconnected prefixes add the component bounds. The uncut graph itself has the same strict bound at its overall scale. Bounded stationary holomorphic currents do not change it, even at arbitrarily high jet order. This proves convergence after the Gaussian contractions and justifies taking the projective limit for small complex $\epsilon$. The remaining overall radial integral can use a large-time damping, equal to one at the origin. No infrared limit is needed for the residue.

## 3. The BMHV coefficient

With physical external momenta,
$$
 \langle-\hat p_f^2\rangle=\epsilon R_{ff},\qquad
 R_{ff}=\partial_{t_f}\log U,\qquad
 \sum_{\substack{f\\\mathrm{cuts}}}t_fR_{ff}=n .
$$
Keep hatted external terms on proper subgraphs in the full forest. At this saturated projection no lower dressing remains by §2. An external hatted mean at the overall scale is regular in the radial integral and vanishes on projection.

For $n>0$ scaling every $t_f$ by $\tau$ gives $\tau^{-n/2}$ from the real moment and $\tau^{-nd/2}$ from the determinant. There is one more $\tau^{-1}$ from $R_{ff}$. The measure gives $\tau^{2n}d\tau$. The pole is therefore
$$
 \epsilon\int_0^1\tau^{n\epsilon-1}d\tau=\frac1n .
$$
Using §2 the sum of all $R_{ff}N_f$ is $nN_g/t_g$ for any chosen edge $g$. The factor $n$ cancels exactly. Each line gives $\pi$, each integrated vertex $1/\pi$ and the loops give $(4\pi)^{-3n/2}$. Thus for the ordered contraction its kernel, including the loop parameter, is
$$
 \left(\frac{\hbar}{2\pi i}\right)^n
 \frac{\pi^n}{(4\pi)^{3n/2}}
 \int_{t_g=1}
 U^{-3/2}\langle N_g\rangle\,
 \prod_{\substack{f\ne g\\\mathrm{parameters}}}dt_f\,
 \prod_{\substack{j\\\mathrm{contracted\ derivatives}}}(\pm y_{f_j}) .
$$
The section measure uses positive Lebesgue variables with the fixed ordered-cut sign in $N_g$. Changing the section gives the same integral by homogeneity. For the coefficient of $\hbar^n$ remove that power. Use $1/(n+1)!$ for the labelled integrated vertices in the source formula and the sign of moving the odd letters to the front in pairing order. The remaining factors stay in their original order. Substitute each $\lambda_v$ by the derivative on the surviving factors at $v$. The root value is set by conservation **before** this substitution. For $n=0$ the contact is precisely the one-edge rule in [PHYSICAL §4](PHYSICAL.md#4-the-bottom-differential-and-the-gauge-connection). The single-cut representation also computes the small-time boundary with a heat propagator. On the section $\min t_f=1$ the boundary contact sets that edge to one, and the remaining integration cells partition the projective domain.

## 4. Bulk and relative complex

Each interaction supplies at most one dual, namely $\mathbf B$ or $\boldsymbol\psi$. Each line consumes one. In the bulk $2n+1\le n+2$ gives $n\le1$. At $n=1$ the real moment is odd. Hence the bulk master equation reduces to the classical one, including the full potential. For an insertion with $m$ dual slots and $l$ potential or level vertices, the same test gives $n+l\le m$. Two parallel edges already violate the uncut subset bound. Thus a vertex sends at most one edge to the root.

The relative complex takes constant invariants without an undifferentiated gauge ghost. A surviving bare ghost from a cubic vertex is detected by shifting that ghost by a constant. This leaves a bivalent vertex without a holomorphic injection. A vertex of valence at most one in a nontrivial saturated graph violates the subset bound on removing it. At valence two with zero injection, the two currents have the same magnitude with their oriented signs. Choose a different cut and integrate over the intermediate real position. Its conditional mean divides the total real difference in the ratio of the two times. After extracting the two exterior variables of this vertex the numerator is the determinant of the two line covectors $(r_f,-4y_f)$. It is linear in the two real currents, and their conditional means also agree up to the same signs. The determinant therefore integrates to zero. This applies to an isolated level vertex with two internal lines as well. A derivative on the constant shift is zero. The argument is unchanged by holomorphic jets. It proves that the higher corrections preserve the relative complex. At tree level undifferentiated ghosts cancel on invariants by the gauge action. In the extended equation the same bivalent calculation makes the rotation Hamiltonian terminal. The differential on shifted words is the indicated graph differential plus $i_w$.

## 5. A complete two-loop integral

At two loops the simple saturated graph is $K_4$ with one edge removed. Let $i,j$ be the nonadjacent vertices, and $g$ the edge opposite the missing one. Use the lexicographic ordering of the five edges, oriented toward the larger label, with root $3$. Write $d$ here for the zero-based position of the missing edge in $(01,02,03,12,13,23)$. The determinant and real pair contraction give
$$
 \frac{\langle N_g\rangle}{16t_g}=\frac{(-1)^d\lambda_i\lambda_j}{2U}.
$$
[cuts.py](cuts.py) forms every determinant, keeps the ten off-diagonal covariances before simplification and verifies the corresponding formula on all thirty cuts. The factor $16$ comes from the two $-4$ coefficients.

On $t_g=1$ write $a,b$ for the sums of the two times incident to $i,j$ respectively. The two fractions within these sums run independently from zero to one. The Jacobian is $ab$, $U=a+b+ab$. For $m$ contracted derivatives expand their product after multiplying each current by $U$. A monomial with powers $j_1,j_2$ on $a,b$ and $j_3,j_4$ on the two fractions contributes, for $q=5/2+m$,
$$
 \frac{\Gamma(q-j_1-2)\Gamma(q-j_2-2)\Gamma(j_1+j_2+4-q)}
 {\Gamma(q)(1+j_3)(1+j_4)} .
$$
Integrate the fractions directly and invert $a,b$ in the remaining two integrals. Each $U y_f$ is a sum of cotree monomials times source sums, so the gamma arguments are positive. With $m=0$ this is $2\pi/3$. The result before the vertex factorial and colour in units $\hbar^2/(16\pi^2)$ is
$$
 (-1)^{d+1}\lambda_i\lambda_j/3 .
$$
For missing $01$ a single positive current on $13$ gives $-\lambda_0\lambda_1(\lambda_0+6\lambda_1+2\lambda_2)/30$. The sign changes at the tail. [The replay](cuts.log) compares the source equations with the integrated moments through total degree three. The same calculation tests the cut identity on a four-loop fan and two vanishing controls.
