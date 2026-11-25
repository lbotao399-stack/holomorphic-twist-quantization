# The one-loop rules as an antibracket

The paper *Proof of Holomorphic Twist* states the one-loop supercharge without the letter pairing $\Pi$, the cubic function $\mathcal W$ and the triangle $\mathsf T_\Pi$ of the earlier article. This note records the reformulation and its check.

## Statement

Letters $c,\gamma$ are treated as fields and $b,\beta$ as antifields, with the standard antibracket

$$
\{c^A,b_B\}=\delta^A_B,\qquad\{\gamma^I,\beta_J\}=\delta^I_J,\qquad
\{F,G\}=\frac{\partial_rF}{\partial\varphi}\frac{\partial_lG}{\partial\varphi^+}-\frac{\partial_rF}{\partial\varphi^+}\frac{\partial_lG}{\partial\varphi}.
$$

For two letters $X,Y$ write $\{sX,sY\}=\sum_\alpha c_\alpha\,E_\alpha\otimes E'_\alpha$, where $s$ is the classical BV operator on letters (the $Q_0$ of the earlier notes) and $E_\alpha$, $E'_\alpha$ are the letters of $sX$ and $sY$ that are not contracted. Then

$$
s_1\big[X(z')\,Y(z'')\big]=\frac1{16\pi^2}\sum_\alpha c_\alpha\int_{x_1,x_2\ge0,\ x_1+x_2\le1}\epsilon^{ij}\,\partial_iE_\alpha(z_1)\,\partial_jE'_\alpha(z_2),
$$

with $z_1=z'+x_1(z''-z')$, $z_2=z'+(x_1+x_2)(z''-z')$. This is the formula of the earlier article with $\mathsf T_\Pi(XY;\mathcal W,\mathcal W)=\{Q_0X,Q_0Y\}_\Pi$: contracting $X$ with one vertex and $Y$ with the other produces $Q_0X$ and $Q_0Y$, and the third contraction is their bracket.

For matrix-valued letters the planar part contracts the last letter of a word of $sX$ with the first letter of a word of $sY$ (factor $N$, no Koszul sign).

The same holds for the physical letters $c,\bar\phi,\psi_1,F^{2,0}$ with $\{c,F^{2,0}\}=i$, $\{\bar\phi,\psi_1\}=-1$.

## Check (`check_bracket_form.py`)

| statement | result |
|---|---|
| $s^2=0$ on the letters, both models | True |
| the brackets are graded antisymmetric | True |
| holomorphic: all sixteen pairs, planar $\{sX,sY\}$ = table of the paper ($\lambda$ symbolic) | True |
| holomorphic: equal to `stage10/tables.json`, which was generated from the Wick contractions | True |
| physical: all sixteen pairs, planar $\{sX,sY\}$ = table of the paper | True |
| physical: equal to `stage10/tables.json` | True |
| the physical model is the holomorphic one under $\gamma=\bar\phi$, $\beta=-\psi_1$, $b=-iF^{2,0}$ (brackets and $s$) | True |

By hand, for matter in a representation $\mathcal R$: $\{s\beta_I,s\gamma^I\}=\operatorname{tr}_{\mathcal R}(t_At_B)\,c^A\otimes c^B$ and $\{sb_A,sc^A\}=-\operatorname{tr}_{\rm ad}(t_At_B)\,c^A\otimes c^B$, which give the two examples of the earlier article with their signs.

## Proof boundary

Established: the rule tables of Stage 10 (and hence the entries confirmed directly in Stage 12) are the planar antibrackets $\{sX,sY\}$ with the stated conventions, exactly.

Not established here: nothing new about the loop integrals; the Koszul signs of the non-planar part for general $\mathfrak g$ and $\mathcal R$ are those of the antibracket by the multilinearity of the numerator identity, and were machine-checked only in the planar matrix setting.
