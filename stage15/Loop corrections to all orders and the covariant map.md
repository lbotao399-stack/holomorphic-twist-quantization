# The loop corrections $Q_n$ in the physical theory, and the map on covariant operators

Paper: Section 10 of *Proof of Holomorphic Twist* (there $Q_n$ is written $s_n$). This note records what was computed.

## 1. What $Q_n$ is in the physical theory

For renormalized composite operators $O_R$ the quantum BV operator satisfies $\hat s_L(O_R[L])=(\hat sO)_R[L]$ with a unique $\hat s=Q_0+\hbar Q_1+\hbar^2Q_2+\dots$ on local operators, $\hat s^2=0$ (Proposition 2.6 of the paper). A change of operator renormalization conjugates it: $\hat s\to(dZ_I)^{-1}\hat s\,dZ_I$. Two equivalent formulas compute it: at the cutoff (graphs with one edge $K_\varepsilon$) and at the scale $L$ (graphs with one edge $K_L$).

## 2. In what sense it agrees with the twisted theory

There is a cochain map $\Phi_\hbar=\iota_\infty^*+O(\hbar)$ with $\Phi_\hbar\hat s^{\rm phys}=\hat s^{\rm hol}\Phi_\hbar$. Choosing the finite operator mixing so that $\Phi_\hbar=\iota_\infty^*$ (an *adapted scheme*) gives $\iota_\infty^*Q_n^{\rm phys}=Q_n^{\rm hol}\iota_\infty^*$ for every $n$. In other schemes the two differ by a conjugation.

## 3. Covariant derivatives: the transfer sets the holomorphic connection to zero

`kernel_h.py`, `linear_map.py`. For a coordinate $x$: $\iota_\infty^*x=\iota^*x-\iota_\infty^*(s^{\rm nl}(h^*x))$. The constant matrix $h^*$ annihilates $V_\mu,c,\lambda_\alpha,\lambda_2^+,\phi,\bar\phi,\psi_1,\bar\psi,\bar F^+$, and $h^*\bar\lambda_{\dot1}=\tfrac12(V_1-iV_2)$, $h^*\bar\lambda_{\dot2}=-\tfrac12(V_3+iV_4)$. Hence, exactly and to all orders in the fields,

| physical | transfer |
|---|---|
| holomorphic gauge field $\mathcal V_a$, so $D_a=\partial_a+[\mathcal V_a,\cdot]$ | $0$, so $D_a\to\partial_a$ |
| $c$ | $c$ |
| $\bar\lambda_{\dot1},\ \bar\lambda_{\dot2}$ | $-\tfrac i2\partial_2c,\ \tfrac i2\partial_1c$ |
| $\bar\phi$ | $\gamma$ |
| $\psi_1$, $\bar F^+$ | $-\tfrac12\beta$ each |
| $\lambda_2^+$ ; $F^{2,0}$ | $i\,b$ ; $0$ |

(signs for the ghost normalized by $Q_0c=c^2$). The complete linear dictionary for all 16 + 24 coordinates is in `linear_map.log`.

**Not done:** no graph of the physical theory with a gauge-field leg from a covariant derivative was computed. The direct computations of Stage 12 have two external legs.

## 4. Structure of $Q_n$ (holomorphic theory, hence physical theory in an adapted scheme)

Graphs: operator, $n+1$ cubic vertices, $2n+1$ edges. $Q_n$ maps $k$ letters to $k+1-n$ letters, adds $2n$ holomorphic derivatives, and lowers the number of letters of antifield type ($b,\beta$; physically $F^{2,0},\psi_1$) by $n+n_{\bar W}$. So $Q_n=0$ on operators with fewer than $n$ such letters; no correction on operators with none; one-loop exact on operators with one (Konishi).

## 5. Nilpotency (`check_nilpotency.py`)

| statement | result |
|---|---|
| $Q_0Q_1+Q_1Q_0=0$ on all words of 1, 2, 3 letters, derivative polynomials of degree ≤ 3, 2, 1 | True |
| $Q_1^2=0$ on pairs | True |
| $Q_1^2\ne0$ on triples | 20 of 64 |

## 6. The two-loop term is forced (`bootstrap_Q2.py`, `moments_Q2.py`)

Ansatz: three adjacent letters $\to$ two letters, kernel $C\,\kappa^2\epsilon(k,k')^2$, 35 unknown $C$. The equation $Q_1^2+Q_0Q_2+Q_2Q_0=0$ on words of 2 and 3 letters: 646 equations, unique solution,

$$Q_2[XYZ]=\frac{\kappa^2}{24}\sum (sX)_{EU}\{U,V\}(sY)_{VW}\{W,V'\}(sZ)_{V'E'}\;\epsilon^{ij}\epsilon^{kl}\,\partial_i\partial_kE\,\partial_j\partial_lE',\qquad\kappa=\frac N{16\pi^2}.$$

With one derivative the first moments of the measure are also forced: $(M,a_0,a_1,b_0,b_1)=(\tfrac1{24},\tfrac1{48},\tfrac1{72},\tfrac1{144},\tfrac1{72})$, those of the flat measure on $R_2$.

## 7. A closed formula for all $n$ (`qn.py`, `check_Qn.py`, `check_Qn_more.py`)

$$Q_n[X_0(z_0)\cdots X_n(z_n)]=\kappa^n\sum B_n\int_{R_n}d^n\alpha\,d^n\beta\,(\epsilon^{ij}\partial_i\otimes\partial_j)^n\,E(\textstyle\sum\alpha_jz_j)\,E'(\sum\beta_jz_j),$$

$R_n=\{\alpha_0/\beta_0\ge\dots\ge\alpha_n/\beta_n\}$ in (simplex)$^2$, volume $1/(n!\,n!\,(n+1)!)$; $B_n$ the chain of $n$ antibrackets.

| order of $\hat s^2$ | words | derivatives | vanishes |
|---|---|---|---|
| $\hbar^2$ | all of 2, 3 letters | degree ≤ 2 | True |
| $\hbar^2$ | all of 4 letters | none | True |
| $\hbar^3$ | all of 3 letters | degree ≤ 1 | True |
| $\hbar^3$ | all of 4 letters; gauge words of 4 (degree ≤ 1) and 5 letters | — | True |
| $\hbar^4$ | all of 4 letters; gauge words of 5, 6 letters | none | True |
| $\hbar^5$ | gauge words of 5 letters | none | True |

## Proof boundary

Established: sections 1–4 (proofs in the paper, given the cited theorems); the exact statements of sections 5–6 as linear algebra; the tests of section 7.

Not established:

- the formula of section 7 for $n\ge2$ is a conjecture supported by nilpotency; it is not derived from the graph integrals;
- section 6 determines the two-loop term of the actual quantization only if the one-loop operator of Theorem 8.1 is exact on the complex of letters, not merely correct up to exact terms;
- everything in sections 5–7 is for matrix-valued letters, planar part;
- no two-loop graph was evaluated, in either theory; no physical graph with a gauge-field leg from a covariant derivative was evaluated;
- the adapted scheme is not constructed beyond one loop and two legs; it is not Lorentz covariant in general;
- covariant representatives of outputs are closed on shell; their off-shell completions exist but are not written.
