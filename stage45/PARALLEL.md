# Parallel edges at arbitrary loop order

[Path signs](GAUGE.md) · [Matter line values](lines.log) · [Matter checks](parallel.log) · [Gauge topology](seagull.log)

## 1. One polynomial potential

Use the chiral block of [Stage 23](../stage23/manuscript_cubic.py#L167-L205), with one species, off shell. Work to first order in $W$, at zero order in its conjugate and in the gauge coupling. The vertex is
$$
 F W'(\phi)+W''(\phi)\psi_+\psi_- .
$$
Let $\mathcal O=(M\psi^{\ddagger-})\bar\phi^n$. It is closed under the free differential $M$. The order-$n$ operation using one bulk vertex needs $n+1$ contractions. Only lines between the two vertices contribute. The $n$ contractions to $\bar\phi$ act by $n$ derivatives in $\phi$, without an extra factorial. Each contraction uses all assignments to the corresponding potential legs. On the first interval let $a=1-t$. Write $p$ for the outgoing momentum **of the entire output**, and keep $(16\pi^2)^{-n}$ outside the next expressions.

For short time $\varepsilon$, one line at that time and $n$ ordinary scalar lines of times $\ell_j$ give the determinant
$$
 U=\left(\varepsilon\prod_{j=1}^n\ell_j\right)
 \left(\frac1\varepsilon+\sum_{\substack{1\le j\le n\\\mathrm{ordinary\ lines}}}\ell_j^{-1}\right).
$$
This is the determinant lemma on a diagonal matrix with the short-time rank-one term. With $x_j=\varepsilon/\ell_j$, $S=1+\sum_{\substack{1\le j\le n\\\mathrm{ordinary\ lines}}}x_j$, the integral becomes
$$
 \varepsilon^{-n}\int_{[0,1]^n} \frac{d^n x}{S^2}
                 \exp(-\varepsilon p^2/S).
$$
The upper-time tail omitted at finite $L$ is removed in the smooth dressing. Proper divergent subgraphs also contain both vertices. Contracting them leaves only self-contractions. In the full heat prescription each is a pure negative power of $\varepsilon$ or zero. Therefore no singular insertion or finite lower Ward value times the remaining self-contractions has a finite coefficient. This also follows by keeping the upper time finite in [GAUGE §2](GAUGE.md) and removing the smooth tail before normal ordering. One-vertex normal-ordering terms in a merged tree are included. The plane wave in this calculation can have arbitrary $p^2$.

With $H_j$ the harmonic number $\sum_{\substack{1\le i\le j\\\mathrm{harmonic\ series}}}1/i$, the finite scalar multiplier of $(-p^2)^n$ is
$$
\begin{aligned}
 A_n&=\frac1{n!}\int_{[0,1]^n} S^{-n-2}\,d^n x\\
 &=\frac1{n!(n+1)!}
 \sum_{\substack{0\le j\le n\\\mathrm{cube\ faces}}}
 \frac{(-1)^j\binom nj}{(j+1)^2}
 =\frac{H_{n+1}}{n!(n+1)!(n+1)} .
\end{aligned}
$$
For the last equality integrate $-(1-v)^n\log v$ on $[0,1]$ by parts using the primitive $(1-(1-v)^{n+1})/(n+1)$. If a second line is fixed at the lower time instead, the corresponding boundary coefficient $C_n$ has $x_1=1$ in the same integral, over the remaining $n-1$ variables.

The line $K$ on the first slot pairs it with $\phi$ by $i\sqrt2$. Thus
$$
 s_{n,t}\mathcal O=i\sqrt2 a^n A_n(-p^2)^n
 \left(F W^{(n+2)}(\phi)+W^{(n+3)}(\phi)\psi_+\psi_-\right).
$$
Here $W^{(j)}$ is the $j$th derivative. For the transport use [the inner pair contraction in CUBIC §2](CUBIC.md). There are $n$ choices of the changed scalar edge. The ordinary edge on $M\psi^{\ddagger-}$ is $-e^{-\varepsilon q^2}$ against $\psi_-$. Its odd reordering cancels this sign. The boundary and double-mark terms, in units $a^{n-1}(-p^2)^n W^{(n+2)}(\phi)\psi_+$, are
$$
 \underbrace{n C_n}_{-R_\varepsilon}
 -\underbrace{n(A_n+C_n)}_{K\text{ with }B_t}
 =-n A_n .
$$
This gives $u_{n,t}\mathcal O$ without a homotopy ansatz. Indeed $M(\psi_+ W^{(j)})=i\sqrt2(F W^{(j)}+W^{(j+1)}\psi_+\psi_-)$. It follows that $\partial_t s_{n,t}\mathcal O=M u_{n,t}\mathcal O$. At this coupling order all products of lower positive loop operators vanish, since one would have to be a free finite tadpole.

At $n=2$ the two separate coefficients are $19/648$ and $-85/648$. Their sum is $-11/108$ and its integral with weight $a$ is $-11/216$. For a quartic potential the output is linear in $F$ or $\psi_+$. This is an explicit nonzero exact change in a nonrenormalizable theory.

For the ordinary physical input $\bar\phi^{n+1}$ the sole family cut is $-R_\varepsilon$ on any of its $n+1$ slots. It supplies an extra $\varepsilon$, lowering the Taylor power by one. Since $(n+1)\int_0^1a^n\,dt=1$, the integrated column is
$$
 U_n(\bar\phi^{n+1})=
 \frac{(-p^2)^{n-1}}{(n+1)!(n-1)!}
 \left(F W^{(n+2)}(\phi)+W^{(n+3)}(\phi)\psi_+\psi_-\right).
$$
The cube integral with exponent $n+1$ here is $1/(n+1)!$. The [check](parallel.py) runs through twelve loops.

## 2. A nonabelian quartic graph

Use the trace normalization of Stage 23 and a two-dimensional matrix block with $t_1=\sigma_1/\sqrt2$, $t_2=\sigma_2/\sqrt2$. Take $V_0=x t_1$, $V_1=y t_2$ and the two other components zero. In this paragraph subscripts $0,1$ are spacetime components. The field coordinates $x,y$ are independent. Since $\operatorname{tr}([t_1,t_2]^2)=-2$,
$$
 -\frac{g^2}4\operatorname{tr}([V_\mu,V_\nu][V^\mu,V^\nu])
 =g^2x^2 y^2,\qquad \partial_x^2\partial_y^2(g^2x^2y^2)=4g^2 .
$$
With $x^\ddagger$ dual to $x$, insert $x^\ddagger x y$ or $x^2 y$ at the root. The [matrix check](seagull.py) gives $P_t(V_\mu,V_\nu)=a\delta_{\mu\nu}D$, $B_t(V_\mu,V_\nu)=0$, $K(x^\ddagger,x)=-1$. At order $g^2$, **the single quartic topology**, in units $(16\pi^2)^{-2}$, gives
$$
\begin{aligned}
 s_{2,t}(x^\ddagger x y)\big|_{\rm quartic}
 &=-4g^2 a^2 \frac{11}{216}(p^2)^2 y(p),\\
 u_{2,t}(x^2 y)\big|_{\rm quartic}
 &=-3\cdot4g^2 a^2\frac16 p^2 y(p).
\end{aligned}
$$
Both vanish on the second interval. The integrated quartic contribution to $U_2(x^2 y)$ is $-2g^2 p^2 y(p)/3$. The cubic exchanges and their proper subtractions are separate terms of the Yang–Mills column. Gauge identities need their sum.
