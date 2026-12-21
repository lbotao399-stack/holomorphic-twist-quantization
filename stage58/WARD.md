# Two independent variations of the same source graph

[Chain calculation](CHAIN.md) · [Rigid check](rigid.log) · [Gauge check](gauge.log) · [Source equation](../stage43/SOURCES.md#4-all-orders-and-the-remainder-at-finite-scale)

## 1. Finite source matching for a complex representation

To evaluate the covariantly paired open line on an arbitrary representation use $\mathcal R\oplus\mathcal R^*$ with pairing
$$
 ((u,f),(v,h))\longmapsto f(v)+h(u),\qquad
 \rho_E\longmapsto\operatorname{diag}(\rho_E,-\rho_E^T).
$$
Transpose with respect to this pairing changes the sign of the extended generator. Project the source onto $\mathcal R$ at both ends. On the ordinary chain the scalar and all generators on the untransposed segment act on that summand. On the transposed segment the two hat lines take it to the other summand and back. Thus the open answer replaces every $\rho^T$ by $-\rho$ **in its original position**. There is no free sum over the two summands. This is an algebraic evaluation of a single open graph. Closed loops of additional physical matter would change the bulk theory and are excluded.

Write $R(\mathcal O)$ for the one-loop unmarked source graph in the given continuation minus this paired evaluation. Evaluate it by [the formula in §4](CHAIN.md#4-individual-answers-and-their-sum) using
$$
 \rho_n^T\cdots\rho_a^T\rho_{a-1}\cdots\rho_1
 -
 (-1)^{n-a+1}\rho_n\cdots\rho_1 .
$$
The portions with no hat line coincide identically. A difference on the open line requires at least two hats. Its ultraviolet pole has zero physical residue before the finite $-2R_1$ term is taken. At fixed Taylor order the remaining coefficient is a local polynomial by the radial calculation. One can subtract at nonexceptional Euclidean momenta with a common infrared prescription before restriction to the plus plane. Ordinary nonlocal terms cancel in this difference. In the [Stage 52 sterile continuation](../stage52/POLE.md) the physical matter line has no hat numerator, so the corresponding difference is **minus** the paired hat contribution. The paired comparison here requires no identification of closed-loop determinants.

For the physical Ward transformation at one loop, change the source by $\delta_1\mathcal O=-R(\mathcal O)$, including the two outside transports. Apply the same linear map to the classical varied source. On the specified projection the tree bracket of a bulk counterterm with this source has no pure gauge output. Differentiating the source once still leaves a matter field or a matter antifield.

Here is the sign directly in the $e^{S/\hbar}$ convention. Freeze the vector multiplet and use the normalized Gaussian average over the matter multiplet in that background. The bare term with the two internal matter ends is the normalized two-point function. In this component every contributing ordinary vertex is quadratic in matter. The source-free disconnected piece divides out. Write $s$ for either the gauge or the rigid variation and $s_{\rm ext}$ for its action on the background. Varying the numerator and denominator and integrating the linear matter variation by parts gives
$$
 s_{\rm ext}\langle\mathcal O\rangle
 -\langle s\mathcal O\rangle
 =
 \frac{(-1)^{|\mathcal O|}}{\hbar}
 \langle\mathcal O\,sS\rangle_{\rm connected}.
$$
The linear variation's field-independent divergence cancels against the denominator. Equivalently this identity follows by differentiating the matrix inverse of the quadratic matter operator. Use the auxiliary completion of the letter. In the massless coefficient without potential vertices the free $F$ insertion has no partner and the auxiliary equation removes it. The [operator defects](../papers/I_dr_axiomatic/sections/s09_general.tex#L62-L68) of the two matter letters vanish. Every elementary transformation on the retained exterior gauge and gaugino slots is the same in the two evaluations. The other elementary variations vanish on these backgrounds, including $QD$ with its minus derivative.

Subtract the two identities. The raw difference of the marked graphs equals
$$
 s_{\rm ext}R(\mathcal O)-R(s\mathcal O).
$$
The source equation adds its negative. This explains the prescription at every gauge degree. In particular the variation of a connection on either source segment multiplies the original unmarked matter contraction. It occurs once in each term and cancels. Omitting the term on the varied operator would count it once. The remaining supersymmetry variation acts on the interior line by $QV_{+\dot a}=-2\bar\lambda_{\dot a}$, $Q\bar\lambda_{\dot a}=0$. The gauge variation on the interior line also has the two endpoint rotations below. The counterterms have been fixed by the unmarked graph before either marked answer is read.

## 2. The order-two and order-three inputs to the check

Read $C,D,E$ as the actual ordered gauge matrices in [rings.json](rings.json), with lowercase $c,d,e$ denoting their reference transposes **only in matrix words**. Use the two-component pairing in [CHAIN §3](CHAIN.md#3-open-majorana-chain). In the table, $L$ is the barred gaugino in slot $C$, $M$ and $N$ are the connections in the order they occur along the indicated region. Write the displacement in full to distinguish it from the transpose of $D$. Entries give $R$ without the common $i\sqrt2\,g^n/(16\pi^2)$ and the ordered exponential.

| Region | Matrix word | Coefficient |
|---|---|---|
| $CD$ | $(d+D)C$ | $-M\wedge L$ |
| $CDE$ | $(e+E)DC$ | $((\alpha-\beta)\cdot L)(M\wedge N)$ |
| $CDE$ | $(ed-ED)C$ | $((\alpha-\beta)\cdot N)(M\wedge L)$ |
| $DCE$ | $(e+E)CD$ | $-((\alpha-\beta)\cdot M)(N\wedge L)$ |

Exchange $D,E$ with their momenta and polarizations for the other three orders. For $CD$, acting on the vector with $Q$ gives $2i\sqrt2(d+D)C(L\wedge\bar\lambda_D)$ in the loop and coupling units. The raw rigid graph gives $2i\sqrt2 dC(L\wedge\bar\lambda_D)$. Their difference is $-2i\sqrt2 DC(L\wedge\bar\lambda_D)$. The gauge variation $sV=\partial c+g[V,c]$ has linear contribution $-\sqrt2(d+D)C(p_D\wedge L)$, with the odd ghost written after $L$. This is exactly the [raw ghost row](gauge.log). Its restored value is zero.

## 3. Face calculation for the gauge identity

In external order $L_C,c_D,V_E$ let $p_C,p_D,p_E$ be the three independent momenta. On $t_C>t_D>t_E$ write $K=t_Cp_C+t_Dp_D+t_Ep_E$ and use the phase $e^{i\beta\cdot(p_C+p_D+p_E)+i(\alpha-\beta)\cdot K}$ of [CHAIN §2](CHAIN.md#2-why-the-simplex-is-ordered). For each of the words $eDC,edC$ the raw ghost density divided by $\sqrt2$ in the common loop units is
$$
 \big((\alpha-\beta)\cdot(K-p_C)-3i\big)(V_E\wedge L_C)
 -((\alpha-\beta)\cdot L_C)(V_E\wedge p_D).
$$
The first parenthesis times the phase is $-i$ times the divergence of the phase times $(t_C-1,t_D,t_E)$. Its flux at $t_C=1$, $t_E=0$ and $t_D=t_E$ is zero. On $t_C=t_D$ the difference of the second and first components is $1$. The remaining integrated row is the second term plus the face $-i(V_E\wedge L_C)$ at that collision.

The code [gauge.py](gauge.py) subtracts the derivative variation of the unmarked answer. For each residual polynomial the coefficient of the first momentum component in slot $j$ divided by $i(\alpha-\beta)^1$ gives a candidate flux. Exact polynomial division, the other momentum components and the whole divergence are checked before taking any face. This proves the same identity for degenerate displacements. The upper and lower faces are evaluated separately. Merging $D$ with another slot gives the commutator at that slot. At a transposed generator transpose the **entire** commutator. Merging $D$ with the end at $t_D=0$ gives $-DR$ and at $t_D=1$ gives $+RD$ from $-R(s\mathcal O)$ in the fixed odd order.

| Gauge power | Rigid rows before matching | Rigid rows after matching | Ghost differences requiring integration | Nonzero net face terms | Mismatches |
|---|---:|---:|---:|---:|---:|
| 2 | 2 | 2 | 0 | 0 | 0 |
| 3 | 8 | 6 | 8 | 12 | 0 |
| 4 | 40 | 24 | 52 | 80 | 0 |

[Degree three](wilson.log) includes the full 1,432 labelled contractions in the projected channels, with the [quadratic zero](../stage56/chiral.log) used first. Degree four independently enumerates the [rigid](rigid.log) and [gauge](gauge.log) chains after the local vertex cancellations. It tests the interior only. Source segments at any degree are external spectators by the degree-two condition at the root. The test at degree three checks all 12 nonzero contributions from these two segments.
