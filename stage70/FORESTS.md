# The auxiliary contact with two sets of parallel lines

[Physical insertion](README.md) · [Rational implementation](kernel.py) · [Second evaluation](verify.py)

## 1. Reduction to one momentum

Let $m$ scalar lines run from the source to the chiral vertex, $h$ from the barred to the chiral vertex, with $m,h\ge1$. There is also the distinguished auxiliary line of [the source calculation](README.md#2-derivation-from-the-untwisted-theory). Write $n=m+h-1$ for the loop number, $N=n-1$. The external momenta at the two vertices are $P,Q$ in this order, $S=P+Q$. Take external hatted components zero after renormalizing open subgraphs. In $d=4-2\epsilon$ put $D=d/2$ in the momentum integrals.

For the $m$ tagged scalar inputs let $d_i$ be the jet order at slot $i$ and $k_s$ the total scalar jet order. Let $L_+^{\mathbf d}$ denote the product of the selected plus components of $L$ over all these jets, with both dotted components allowed. Strip $i$ per derivative. Fix the total momentum $L$ on the bundle. Its convolution, with one measure $d^dp/(2\pi)^d$ per independent momentum and one massless propagator per line, is
$$
\begin{aligned}
 B_m(L)&=\frac{C_m(\epsilon)}{(4\pi)^{(m-1)D}}
   \frac{\Gamma(a)L_+^{\mathbf d}}{(L^2)^a},&
 a&=m-(m-1)D=2-m+(m-1)\epsilon,\\
 C_m(\epsilon)&=
 \frac{\prod_{i=1}^m\Gamma(1-\epsilon+d_i)}
 {\Gamma(m(1-\epsilon)+k_s)} .
\end{aligned}
$$
To derive it, assign each propagator a Schwinger time $s_i$ and insert the Fourier integral imposing the total momentum. For Fourier variable $z$, every centered plus-plus contraction vanishes. The mean on the $i$th line is $iz_+/(2s_i)$. Integrate $s_i$ using
$$
 \int_0^\infty ds_i\,s_i^{-D-d_i} e^{-z^2/(4s_i)}
 =\Gamma(D-1+d_i)(z^2/4)^{1-D-d_i}.
$$
Represent the product power $(z^2/4)^{-m(D-1)-k_s}$ by a single Laplace parameter $t$. The $z$ integral with $e^{-iz\cdot L}$ gives $(4\pi/t)^D e^{-L^2/t}$ and $(L_+/t)^{\mathbf d}$ from $(iz_+/2)^{\mathbf d}$. The remaining integral is
$$
 \int_0^\infty t^{-1-a} e^{-L^2/t}\,dt=\Gamma(a)(L^2)^{-a}.
$$
The identities use meromorphic continuation of propagator powers. For the $h$ lines set all jet orders zero. Denote their exponent by $b=2-h+(h-1)\epsilon$ and their gamma quotient by $C_h$.

Take $q$ from the source along the distinguished line. The three denominators in the remaining integral are $q^2$, $((q-Q)^2)^b$ and $((q-S)^2)^a$. The numerator is $-\hat q^2 q_+^{\mathbf e}(S-q)_+^{\mathbf d}$, with $\mathbf e$ the jet list on the fermion input. Use simplex variables $u,v,w$ respectively, $u=1-v-w$, all nonnegative. Then
$$
 K=vQ+wS,\qquad
 \Delta=uvQ^2+uwS^2+vwP^2,\qquad
 \mathcal P=K_+^{\mathbf e}(S-K)_+^{\mathbf d}.
$$
The hatted covariance in $-\hat q^2$ is $-(d-4)/2=\epsilon$ times the inverse total Schwinger time. A plus component can pair neither with another plus component nor with a hat. Thus the remaining momentum integral, including the two bundles, is
$$
 \frac{C_m(\epsilon) C_h(\epsilon)}{(4\pi)^{nD}}\,
 \epsilon\Gamma(-N+n\epsilon)\,
 \mathcal I((m-1)\epsilon,(h-1)\epsilon,n\epsilon),
$$
where the initially convergent power integral continued in its exponents is
$$
 \mathcal I(x,y,t)=
 \int_{v,w\ge0,\ v+w\le1}
 w^{1-m+x}v^{1-h+y}\Delta^{N-t}\mathcal P\,dv\,dw .
$$

## 2. Subtractions with open hatted momenta

A subgraph involving all three vertices leaves only tadpoles on contraction. A proper subset of the $m$ or $h$ lines on a single edge leaves a tadpole on that edge. Polynomial numerators and plus derivatives do not introduce a scale. The same statement holds successively inside a forest. The only proper subtractions with a surviving cograph are the entire $m$ or $h$ bundle when it contains at least two lines. Taking both leaves a scaleless line. In particular the bundle pole for $m\ge2$ uses the **full** $d$-dimensional $L^2$,
$$
 K_{\rm pole}B_m=
 \frac{C_m(0)(-1)^{m-2}}{(4\pi)^{2(m-1)}(m-1)!\epsilon}
 (L^2)^{m-2} L_+^{\mathbf d}.
$$
Here $K_{\rm pole}$ keeps negative powers in the Laurent expansion. Replacing $L^2$ by its barred part inside this counterterm changes the enclosing finite term.

Use nonexceptional Euclidean invariants first. The only polar parts of $\mathcal I$ near zero have the form
$$
 \mathcal I(x,y,t)=\frac{A(y,t)}x+\frac{B(x,t)}y+C(x,y,t).
$$
Omit the first term for $m=1$ and the second for $h=1$. For example
$$
 A(y,t)=\int_0^1 v^{1-h+y}
 [w^{m-2}]\big(\Delta^{N-t}\mathcal P\big)\,dv .
$$
The bracket denotes a Taylor coefficient at $w=0$. To verify this expansion, near the common endpoint put $v=r z,w=r(1-z)$. The radial exponent is $1+x+y-t$ or higher. Each angular endpoint has a single power integral, and their neighborhoods can be separated. At $v=1$ the Taylor coefficient in the last display contains at least the power $(1-v)^{h-t}$. Equivalently set $w=(1-v)z$ before taking that residue. This also justifies keeping $t$ separate. There is no double pole in $x,y$.

At the $m$ subtraction the product of $1/\Gamma(a)$ from the last integration and the endpoint pole $1/x$ gives $(-1)^{m-2}(m-2)!$. With the preceding bundle residue this gives the term to subtract
$$
 \frac{C_m(0) C_h(\epsilon)}{(4\pi)^{2(m-1)+hD}}\,
 \frac{\epsilon\Gamma(-N+h\epsilon)}{(m-1)\epsilon}
 A((h-1)\epsilon,h\epsilon).
$$
For the $h$ subtraction exchange $m,h$ with their jet lists and $A,B$. The full pole subtraction after these two operations removes only the remaining negative powers.

## 3. Finite polynomial

Write $H_j$ for the harmonic number, with $H_0=0$. The logarithmic derivative of the regular gamma quotient at zero is
$$
 L_m=m H_{m-1+k_s}
 -\sum_{\substack{1\le i\le m\\\mathrm{scalar\ slots}}} H_{d_i},
 \qquad L_h=h H_{h-1}.
$$
The factor $\epsilon\Gamma(-N+j\epsilon)$ has leading term $(-1)^N/(jN!)$. Its next coefficient is independent of $j$. This cancels the gamma derivative against the proper subtractions. The scale terms and the derivatives of $A,B$ with respect to $t$ cancel by the same equality. For instance the coefficients of $\partial_t A$ are $n/n-h/h=0$. This is where the logarithms of the external invariants drop out.

In units $(16\pi^2)^{-n}$, define the common factor
$$
 \frac{(-1)^N}{n!}\,C_m(0)C_h(0).
$$
After removing this factor the remaining pole coefficient is $-A/h-B/m$ and the finite polynomial is
$$
 \boxed{\displaystyle
 C+\left(\frac{L_m}{m-1}-\frac{L_h}{h}\right)A
 -\frac{h-1}{h}\partial_y A
 +\left(\frac{L_h}{h-1}-\frac{L_m}{m}\right)B
 -\frac{m-1}{m}\partial_x B .}
$$
All entries are evaluated at zero. Omit the entire $A$ contribution when $m=1$, and the entire $B$ contribution when $h=1$. The [evaluator](kernel.py) includes the common factor.

For an explicit formula expand $\Delta^N\mathcal P$ in $u,v,w$ before setting $u=1-v-w$. For each monomial $u^l v^j w^k$ let $\alpha=2-m+k$, $\beta=2-h+j$, $s=\alpha+\beta+l$. Since each factor of $\Delta$ contains $v$ or $w$, $\alpha+\beta\ge2$. The meromorphic moment at $t=0$ is
$$
 \frac{l!\,\Gamma(\alpha+x)\Gamma(\beta+y)}
      {\Gamma(1+s+x+y)} .
$$
If $\alpha,\beta>0$, take its value at zero for $C$ and set both residues to zero. If $\alpha\le0$ then $B=0$ and
$$
 A=\frac{(-1)^{-\alpha}l!(\beta-1)!}{(-\alpha)!\,s!},
 \qquad C=A(H_{-\alpha}-H_s),
 \qquad \partial_y A=A(H_{\beta-1}-H_s).
$$
For $\beta\le0$ interchange the two exponents and residues. This evaluates arbitrary jets with rational coefficients. At $n=2$ with no jets the result before dividing by $h!$ is

| $(m,h)$ | Remaining pole coefficient | Finite polynomial |
|---|---|---|
| $(2,1)$ | $Q^2/12$ | $-(S^2+P^2)/12-Q^2/72$ |
| $(1,2)$ | $S^2/12$ | $-(Q^2+P^2)/12-S^2/72$ |

At one loop set $t_1=1-w$, $t_2=u$. Then $S-K=t_1P+t_2Q$, $K=(1-t_1)P+(1-t_2)Q$, $0<t_2<t_1<1$. This is the full [one-loop map](../stage59/WZ.md#4-the-physical-operation).

## 4. Constant barred block

At $h=1$ with $Q=0$ one has $m=n$, $K=wP$ and $\Delta=w(1-w)P^2$. There is no endpoint residue, since $N=m-1$. If $d_0$ is the fermion jet order, the remaining moment is
$$
 \int_0^1 w^{d_0}(1-w)^{m+k_s}\,dw
 =\frac{d_0!(m+k_s)!}{(m+k_s+d_0+1)!}.
$$
Including the common factor, the answer is
$$
 \frac{(-1)^{m-1}(m+k_s)\prod_{i=0}^m d_i!}
      {m!(m+k_s+d_0+1)!}
 (P^2)^{m-1}P_+^{\mathbf d}P_+^{\mathbf e}.
$$
This limit may also be computed without the simplex. The two denominators in series become $-\hat q^2/(q^2)^2$, and the $m$-line subtraction leaves a scaleless integral. The direct two-denominator weights are $w^{a-1}(1-w)$, with $a$ as in §1. Multiplication by $[w(1-w)]^{N-m\epsilon}$ gives the same moment at zero.

## 5. A separate Laurent calculation

In [verify.py](verify.py) differentiate $i,j,k$ times in $P^2,Q^2,S^2$, respectively, with $i+j+k=N$. The falling factorial from $\Delta^{N-t}$ converts $\Gamma(-N+t)$ to $(-1)^N\Gamma(t)$. Divide by $i!j!k!$ to extract the monomial. In this differentiated integral set $P^2=0$, $Q^2=S^2=1$ by continuation in the invariants, so that $\Delta=u(1-u)$. The only new zero is on $u=0$, which carries the integrable exponent $l-t$. The $v,w$ endpoints maintain the same residues. The two beta integrals in $u$ and $v/(1-u)$ give
$$
 \frac{\Gamma(\alpha+x)\Gamma(\beta+y)}{\Gamma(\alpha+\beta+x+y)}
 \frac{\Gamma(l+1-t)\Gamma(\alpha+\beta+x+y-t)}
      {\Gamma(1+s+x+y-2t)} .
$$
For the $m$ counterterm take the anomalous factor $\Gamma(\alpha+x)$ at its pole part in $x=(m-1)\epsilon$ and put $x=0$ in every other factor, $t=h\epsilon$. Use the corresponding operation for the other side. Expand the three Laurent products independently. The [tests](verify.log) use the alternative jet expansion in $v,w$ alone, several values of the scale logarithm and a formal replacement for Euler's constant before cancellation.
