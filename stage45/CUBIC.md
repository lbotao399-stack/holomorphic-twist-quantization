# A complete two-loop column with two different cubic vertices

[Family rules](GAUGE.md) · [Wick calculation](wick.py) · [Integrals](cubic.py) · [Results](cubic.log)

## 1. Polarization

Use five massless chiral multiplets with diagonal unit kinetic metric. Extract the coefficient $W_{123}\bar W^{345}$ of two symmetric third derivatives of the superpotential and its conjugate. Equivalently take the terms $W_{123}\phi^1\phi^2\phi^3$ and $\bar W^{345}\bar\phi_3\bar\phi_4\bar\phi_5$ in the two potentials and keep the coefficient of their product. Conjugate vertices of the other flavour type do not enter this coefficient. Work at gauge coupling zero. The component vertices are the polarizations of [Stage 23](../stage23/manuscript_cubic.py#L195-L205). The auxiliary terms are $F^I W_I,\bar F_I\bar W^I$ and the spinor terms are $W_{IJ}\psi_+^I\psi_-^J,-\bar W^{IJ}\bar\psi_{\dot+I}\bar\psi_{\dot-J}$.

Let $M$ be the free BV differential and $\psi^{\ddagger-}_1$ the dual of $\psi_-^1$. The two columns for $d$ identical plus derivatives on site 4 are
$$
 \mathcal O_d=(M\psi^{\ddagger-}_1)\bar\phi_2\partial_{+\dot+}^{\,d}\phi^4,\qquad
 \mathcal O'_d=(M\psi^{\ddagger-}_1)\bar\phi_2\partial_{+\dot+}^{\,d}\psi_-^4 .
$$
Write $N=i\sqrt2$ in this calculation, as in the matrix script. Since $M\phi^4=-N\psi_-^4$, $M\mathcal O_d=N\mathcal O'_d$ and $M\mathcal O'_d=0$. The input contains a dual and is a test of the unprojected differential.

For one outgoing field flavour fixes every pairing. Lines 1 and 2 run from the insertion to $W$, line 3 from $W$ to $\bar W$, line 4 from the insertion to $\bar W$. The remaining flavour is 5. There are no self-pairings on the original vertices. At the mixed coefficient there is only one common bulk flavour, so no loop bulk correction between the two cubic vertices. Removing a vertex or identifying a tree pair is included in the lower dressing. Work in units of $W_{123}\bar W^{345}/(16\pi^2)^2$ throughout. On the first interval set $a=1-t$ and $b=1-2t/3$, the scalar and positive-chirality line weights. On the second interval all matter lines are constant with $a=0$.

## 2. Inner graph and its local part

With short time $\varepsilon$ write $H(q)=e^{-\varepsilon q^2}$ and $D(q)=H(q)/q^2$. In the short-distance calculation take the upper end to infinity after the local subtractions. The Fourier routing uses momentum $q$ on edge 3, $l=p-q$ on 4 for external momentum $p$. At the two ends of edge 1 the [free matrices](lines.log) give
$$
 K(M\psi^{\ddagger-}_1,\phi^1)=N,\qquad
 P_t(M\psi^{\ddagger-}_1,\psi_-^1)=-H,\qquad
 R_t(M\psi^{\ddagger-}_1,-)=B_t(M\psi^{\ddagger-}_1,-)=0
$$
on the unbarred fields. Edge 2 has $P_t(\bar\phi_2,\phi^2)=aD$, $-R_t(\varepsilon)(\bar\phi_2,\phi^2)=\varepsilon H$, $B_t(\bar\phi_2,\psi_-^2)=-N(D+\varepsilon H)/2$. The last identity uses
$$
 q^2\int_\varepsilon^\infty \ell e^{-\ell q^2}\,d\ell=D(q)+\varepsilon H(q).
$$
Omit the spectator on 4. With subscripts indicating line numbers, the three contractions of the inner graph are
$$
\begin{array}{c|l}
 \text{ordinary} & aH_1D_2\,\psi_+^3\\
 K_1 & NaH_1D_2\,F^3\\
 -R_2,\ K_1B_2 & H_1\big(\varepsilon H_2-D_2-\varepsilon H_2\big)\psi_+^3 .
\end{array}
$$
The sign on moving $\psi_-^1$ past $\psi_+^3$ cancels the first-line minus sign in $P_t$. The one-form calculation needs both summands. The independent [slot enumeration](wick.log) retains all four momenta until after this check.

The scalar convolution in heat units is
$$
 \int\frac{d^4k}{\pi^2}H(k)D(q-k)
 =\int_\varepsilon^\infty\frac{d\ell}{(\varepsilon+\ell)^2}
 \exp\left(-\frac{\varepsilon\ell}{\varepsilon+\ell}q^2\right)
 =\frac1\varepsilon\int_{1/2}^{1} e^{-u\varepsilon q^2}\,du .
$$
Its singular term is $1/(2\varepsilon)$ and its finite local term is $L(q)=-3q^2/8$. Denote the convolution minus $1/(2\varepsilon)$ by $g(q)$, and $g(q)-L(q)$ by $J(q)$. These lower-case $g$ and $L$ are integral functions in this example.

The ordinary counterterm is $-a\psi_+^3/(2\varepsilon)$. Acting on it by $M$ and by $\partial_t$ subtracts the corresponding short cut poles. The two local inner columns are $NaL(q)F^3$ and $-L(q)\psi_+^3$. Subtracting their outer dressings changes $g$ to $J$ on inner cuts, including the outer $B$ dressing of the first column. On an outer cut the inner contraction is ordinary and retains $g$.

For completeness the other proper cycles meet all three vertices. After collapse their remaining edge is a tadpole. Its differentiated Gaussian moments are homogeneous negative powers of $\varepsilon$ or zero. The same holds for the boundary moment, and the one-form line has a numerator divisible by a positive power of momentum, by [the matrices](lines.py). Thus their local pole or finite lower insertion times a remaining tadpole has no finite coefficient. At tree contraction the coincident self-pairings of the merged vertex are removed by the same normal ordering. There is no extra finite vertex. In this coefficient one can also do the integrations at fixed upper time and then take the scale-independent answer to infinite upper time. The integrals below involve only positive Gaussian times in a bounded interval times $\varepsilon$, possibly with one unbounded scalar time. Its tail after the indicated Taylor coefficient is bounded by a constant times the reciprocal upper time in rescaled variables. The ordinary propagator on an auxiliary pair has an additional upper kernel at finite scale. Its contributions cancel with the smooth upper dressings or vanish on sending that scale to infinity.

## 3. Outer graph

Write $Z(q)=q_{+\dot a}\bar\psi_5{}^{\dot a}$ and $w=q_{+\dot a}l_-{}^{\dot a}$. The one-form line can end on edge 4 for the second input. With $\operatorname{Fin}$ retaining the finite coefficient of the subtracted integral, include the factor $(i l_{+\dot+})^d$ under **every** integral below. For $s_2$ the only nonzero result is
$$
 s_{2,t}\mathcal O_d=-N a^2 b
 \operatorname{Fin}\int \frac{d^4 q}{\pi^2}\,
 J(q)H(q)D(l)\,(i l_{+\dot+})^d\bar\phi_5 .
$$
For the two $u_2$ columns use the common scalar expression
$$
\begin{aligned}
 &-ab J(q)D(q)D(l) &&\text{inner transport}\\
 &-\tfrac23a^2 J(q)\big(D(q)+\varepsilon H(q)\big)D(l)
                  &&\text{inner cut and }B_3\\
 &+\varepsilon g(q)\big(\tfrac23a^2 H(q)D(l)+abD(q)H(l)\big)
                  &&\text{outer boundaries}.
\end{aligned}
$$
Multiply the sum by $Z(q)$ for $\mathcal O_d$. For $\mathcal O'_d$ multiply by $w\bar\phi_5$ and **add**
$$
 -ab J(q)H(q)\big(D(l)+\varepsilon H(l)\big)\bar\phi_5
 \qquad\text{from the inner cut and }B_4 .
$$
Then integrate with the same measure, powers and finite projection. The ordinary $B$ graph without a cut in [wick.log](wick.log) belongs to the dressing of the free variation. It cancels against that same dressing in [GAUGE §2](GAUGE.md). Dropping the $B_4$ term would leave a nonzero error in the chain identity.

## 4. Exact integrals

For the Gaussian $H(q)^xH(l)^y$ strip $1/\varepsilon^2$. The mean of $q$ is $y p/(x+y)$ and the mean of $l$ is $x p/(x+y)$. Plus components never pair. For the scalar or vector coefficient let $m=0$ or $1$ respectively, and $r=2$ or $1$ for the power of $p^2$. The coefficient multiplying $(ip_{+\dot+})^d$, with the additional $p_{+\dot a}$ stripped in the vector case, is
$$
 \frac{(-xy)^r\,y^m x^d}{r!\,(x+y)^{r+m+d+2}} .
$$
A fixed $H(l)$ takes $y=1$. For $D(l)$ integrate $y$ from one to infinity with a factor $\varepsilon$. Using $z=y/(x+y)$ the integral without this factor is
$$
 \frac{(-x)^r}{r!\,x}\int_{1/(1+x)}^1 z^{r+m}(1-z)^d\,dz .
$$
The factor $\varepsilon^r$ from the momentum expansion is retained when forming the finite term. The only remaining rules on a test function $f(x)$ are
$$
\begin{aligned}
 \varepsilon q^2&\longmapsto-\partial_x,\\
 \varepsilon L(q)H(q)&\longmapsto\tfrac38 f'(1),\\
 \varepsilon g(q)H(q)&\longmapsto\int_{1/2}^1 \big(f(1+u)-f(1)\big)\,du,\\
 g(q)D(q)&\longmapsto-\int_{1/2}^{1}du\int_0^u f(1+v)\,dv .
\end{aligned}
$$
The last rule follows by integrating the exponential once. For $J D$ add $3f(1)/8$. For the $w$ contribution use $w=q^2+q_{+\dot a}p_-{}^{\dot a}$, so the scalar part uses $-\partial_x$ and the vector part contributes with a minus sign.

For $d=0$ the scalar integral in $s_2$, before the factor $-Na^2 b$, gives
$$
 \frac{1499}{10800}-\frac7{96}-\frac{17}{256}=-\frac{91}{172800}.
$$
For $d=1$ the same three terms give
$$
 \frac{20317}{648000}-\frac{11}{768}-\frac{17}{1024}=\frac{4447}{10368000}.
$$
They are the unsubtracted integral, the singular insertion and the finite lower dressing. Both subtractions affect the result.

## 5. Standard endpoint and the two-loop primitive

For $d=1$, strip the common input factor $i p_{+\dot+}$. In the following three rows the output is, respectively, $N(p^2)^2\bar\phi_5$, $p^2Z(p)$ and $(p^2)^2\bar\phi_5$.
$$
\begin{aligned}
 s_{2,t}\mathcal O_1&:\quad \frac{4447(t-1)^2(2t-3)}{31104000},\\
 u_{2,t}\mathcal O_1&:\quad -\frac{(t-1)(91096t-59229)}{15552000},\\
 u_{2,t}\mathcal O'_1&:\quad \frac{(t-1)(155510t-113257)}{31104000}.
\end{aligned}
$$
The two integrated $u_2$ coefficients are $-86591/93312000$ and $184261/186624000$. Apply $M Z(q)=N(w-q^2)\bar\phi_5$ and $M\mathcal O_1=N\mathcal O'_1$. For $[s_1,u_1]$ the outer cut on the two ordinary fields of $u_1\mathcal O_1$ vanishes. The outer boundary on $s_1\mathcal O_1$ uses $\varepsilon L(q)q^2 H(q)D(l)$ and $\varepsilon L(q)H(q)H(l)$ with scalar coefficients $-3/1024$ and $3/1024$. Thus, in the first output units,
$$
\begin{aligned}
 [s_1,u_1]\mathcal O_1&:\quad -\frac{t-1}{1024},\\
 [M,u_2]\mathcal O_1&:\quad\frac{(t-1)(26682t-5201)}{31104000},\\
 \big(s_2^{\rm split}-s_2^{\rm std}\big)\mathcal O_1
 &:\quad\frac1{2048}-\frac{1231}{20736000}=\frac{4447}{10368000}.
\end{aligned}
$$
Differentiating the first row gives the sum of the two commutators pointwise. No $g$- or superpotential-dependent tree commutator with a lower-interaction $u_2$ remains. A two-loop operation using only one of the cubic vertices would require three contractions with it and leave no active output. That vacuum coefficient vanishes. One-vertex tadpoles give zero local finite differential. The second interval is constant. Hence the displayed term is the full specified flavour and field coefficient.

The [script](cubic.py) checks $d=0,1,2,3$ by exact integration. At $d=0$ the lower commutator vanishes. Keeping one derivative is what tests both parts of the transport law.
