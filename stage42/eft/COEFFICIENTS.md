# From jets to a nonzero coefficient at every loop order

[Integral](PERIOD.md) · [Reduction](REDUCTION.md) · [Evaluator](charge.py) · [Exact checks](check_charge.py) · [Output](charge.log)

## 1. Which operator the program computes

Use the zero-form components of [Paper III](../../papers/III_twist/supp_twist.tex). In scalar component labels $I,J$ of the matter multiplet and abstract Lie slots $A,B,C$,
$$
 \mathfrak c=\mathfrak c^{(0)},\qquad
 \widetilde f_{++A}=-4\mathfrak b_A^{(0)},\qquad
 \bar\phi_I=\gamma_I^{(0)},\qquad
 \widetilde\psi_+{}^I=i\sqrt2\,\beta^{(0)I}.
$$

Suppress the zero-form label. The first and last letters are odd. With $[t_B,t_C]=i C^A{}_{BC}t_A$ and $\partial^I=\partial/\partial\gamma_I$, the classical action is
$$
\begin{aligned}
 Q_0\mathfrak c^A&=\tfrac g2 C^A{}_{BC}\mathfrak c^B\mathfrak c^C,\\
 Q_0\mathfrak b_A&=g C^C{}_{AB}\mathfrak c^B\mathfrak b_C+
 ig\gamma_J(t_A)^J{}_I\beta^I,\\
 Q_0\gamma_I&=ig\mathfrak c^A\gamma_J(t_A)^J{}_I,\\
 Q_0\beta^I&=-ig\mathfrak c^A(t_A)^I{}_J\beta^J-\partial^I\bar W .
\end{aligned}
$$

This is the differential on **matched** letters. At tree level their physical representatives use symmetrized covariant plus derivatives, the antifield terms vanish in the on-shell quotient and
$$
 (\partial_{+\dot a_1}\cdots\partial_{+\dot a_k}\mathfrak c)^A
 \longmapsto -2\big(\nabla_{+(\dot a_1}\cdots
 \nabla_{+\dot a_{k-1}}\bar\lambda_{\dot a_k)}\big)^A,\qquad k\ge1.
$$
Use the quantum section for the higher orders of the representatives. The open algebra retains the undifferentiated ghost. The relative algebra takes invariant polynomials independent of it. An individual coefficient of $Q_n$ is a chain coefficient. The page differential also includes all lower insertions on corrections to the input.

## 2. Slot algorithm

Use $S_X$ for the ordered Hessian (left derivative of a right derivative) of $Q_0X$ omitting $-\partial^I\bar W$. In the above coordinates the [Paper I pairing](../../papers/I_dr_axiomatic/sections/s12b_fan.tex#L525-L537) becomes
$$
 \mathsf M_{\mathfrak c^A\mathfrak b_B}=-\mathsf M_{\mathfrak b_B\mathfrak c^A}=-\delta^A{}_B,\qquad
 \mathsf M_{\gamma_I\beta^J}=-\mathsf M_{\beta^J\gamma_I}=-\delta_I{}^J.
$$

1. Select $n+1$ distinct positions in an ordered word. Move them to the front in evaluation order, keeping the other positions fixed relative to each other. Every interchange of two odd letters contributes $-1$.
2. With no potential use the chain $S_{X_0}\mathsf M S_{X_1}\cdots\mathsf M S_{X_n}$. Sum both orientations with weight $1/2$. Integrate a single arm of length $n$ with one free central output. For $n=0$ split derivatives over the two fields by the ordinary Leibniz rule.
3. With a potential, the central input must be $\beta^I$. Start with $-\partial^I\bar W$. Choose a distinct scalar from this polynomial for each arm, counting differentiated occurrences. An arm attached to $\gamma_J$ opens the row $(\mathsf M S_{X_1}\cdots\mathsf M S_{X_{\ell_i}})_{\gamma_J,E}$. Its free letter $E$ is the tip. Keep all remaining scalars at the centre. Enumerate disjoint ordered arms once, for example by increasing position of the first input on each arm. Each arm has output parity equal to its input parity, so permuting two arms changes the input and output signs together. No orientation factor occurs at the distinguished vertex. For $n=0$ there are no arms.
4. Multiply by the moment in [PERIOD §4](PERIOD.md) and $(32\pi^2)^{-n}$. Reinsert untouched spectators on the right. Only then sort the result in the graded-commutative polynomial algebra. The central scalars are even. An odd jet repeated twice is zero.

The gauge-only term has coupling degree $g^{n+1}$ and sends $n+1$ letters to two. A potential term homogeneous of degree $k$ has $n$ gauge vertices, one coefficient of $\bar W$ and $k-1$ outputs. Both add exactly $2n$ dotted derivatives. At fixed input length $m$ the sum ends at $n=m-1$. These bounds apply before an arbitrary change of the source basis.

In [charge.py](charge.py), a letter is a tuple of species, component label and the counts of $\partial_{+\dot+},\partial_{+\dot-}$. Entries in C and rho include $g$ and $ig$ respectively. The potential dictionary uses actual monomial coefficients, including any factorials. The method act returns $(32\pi^2)^n Q_n$. The function physical_row includes the loop factor and the two changes of coordinates above, leaving ghost jets as jets. The scripts use integer gauge coefficients to extract a common power of $ig$ in torus examples. In composition checks every term with a fixed number of potential insertions carries the same power of $ig$.

## 3. Fixed theory, all orders, arbitrarily many arms

Take $r\ge2$ abelian gauge factors. The subscripts $1,\ldots,r$ below label their standard components. Give the chiral fields $1,\ldots,r$ the corresponding unit charges. Add a field labelled $\star$ of charge $(-1,\ldots,-1)$, its opposite labelled $J$, an oppositely charged partner of each unit field and a neutral field $0$. The charge list is vectorlike, so the linear trace and every cubic trace vanish. Set
$$
 \bar W=\bar y\,\gamma_0\gamma_1\cdots\gamma_r\gamma_\star.
$$
The coefficient has mass dimension $1-r$. For each $n\ge r$ take the invariant input
$$
 \mathcal O=\beta^0\beta^1\cdots\beta^r\,\mathfrak b_1^{\,n-r}\gamma_J .
$$
Extract the coefficient, in the indicated order, of
$$
 \big(\partial_{+\dot-}^{\,n-r+1}\mathfrak c^1\big)
 \big(\partial_{+\dot-}\mathfrak c^2\big)\cdots
 \big(\partial_{+\dot-}\mathfrak c^r\big)
 \big(\partial_{+\dot+}^{\,n}\gamma_\star\big)\gamma_J .
$$
In $Q_n\mathcal O$ the coefficient is
$$
\boxed{\displaystyle
 \frac{(-1)^{n+1}\bar y(ig)^n}{(32\pi^2)^n}
 \frac{(n-r)!(r-1)!}{(n+1)!\,n!\,(n-r+1)!}
 \left(\binom{n+1}{r}-1\right).}
$$

**Proof.** The required change in the matter species forces the potential. Its arms have spokes from $\beta,\mathfrak b$ exclusively. The factor $\gamma_J$ stays untouched. The neutral $\beta^0$ must hit the centre. In an abelian theory acting on an open $\gamma_I$, an input $\mathfrak b_1$ continues with $-ig(t_1)^I{}_I$ times the same scalar (the fixed diagonal entry, no trace), and $\beta^I$ ends with the corresponding charged ghost and the same minus sign. In fact
$$
  \mathsf M_{\gamma_I\beta^K}(S_{\mathfrak b_A})_{\beta^K,\gamma_L}
  =-ig(t_A)^L{}_I,\qquad
  \mathsf M_{\gamma_I\beta^K}(S_{\beta^L})_{\beta^K,\mathfrak c^A}
  =-ig(t_A)^L{}_I .
$$
In these matrix-entry formulas $K$ runs over the matter components in the specified basis. A ghost cannot continue because $C^A{}_{BC}=0$ and $\mathfrak b_A$ never appears as an output of an abelian gauge vertex.

Consequently arms $2,\ldots,r$ have length one. Write $m=n-r+1$. If $l$ of the $\mathfrak b_1$ hit the $\star$ arm, then arm 1 has length $m-l$ with $0\le l<m$. At $l=0$ the star is an uncontracted central scalar. All $(n-r)!$ assignments of the identical even inputs occur with the same sign. The central vertex contributes $-\bar y$, and the arms contribute $(-ig)^n(-1)^l$. The ghost tips retain the order of the odd inputs following $\beta^0$.

In [the determinant product](PERIOD.md) keep only the plus momentum of the star and the minus momenta of the ghosts. For $l>0$ every ordinary arm must use the star term of $y_{AB}^{\rm red}$, while the star arm must use the first ghost term. Thus the required coefficient is $(-1)^l\beta_{\star0}^{\,n-l}\beta_{10}^{\,l}$. The determinant sign cancels the star charge sign. The $l=0$ coefficient is one. The moment for all $l$ is
$$
 \frac{1}{(n+1)!}
 \frac{l!}{(m-l)!\,m!}
 \frac{(n-l)!}{l!\,n!}.
$$
Finally
$$
 \sum_{\substack{0\le l<m\\\mathrm{star\ arm\ lengths}}}\frac{(n-l)!}{(m-l)!}
 =(r-1)!\sum_{\substack{1\le j\le m\\\mathrm{first\ arm\ lengths}}}
 \binom{j+r-1}{r-1}
 =(r-1)!\left(\binom{n+1}{r}-1\right).
$$

At $r=3$ the potential is fixed and quintic. Removing $\bar y(ig)^n/(32\pi^2)^n$, the complete sums at $n=3,4,5$ are $1/24,-1/320,19/129600$. At $n=5$ the three-arm part is $1/12960$, the four-arm part $1/14400$. Omitting the latter changes the answer. The physical coefficient for the corresponding completed fermions, curvatures and gaugino jets is the boxed number multiplied by
$$
 (i\sqrt2)^{r+1}(-4)^{n-r}(-2)^r .
$$
This establishes a nonzero action on invariant **operators** at all $n\ge r$. The example has $Q_0\mathcal O\ne0$.

## 4. Quartic example with one abelian factor

For charges $(1,2,-1,-2)$ let $\bar W=\bar y\gamma_1\gamma_2\gamma_3\gamma_4$. The three-arm part without derivatives on the four $\beta$'s vanishes by the tip symmetry in [PERIOD §4](PERIOD.md). With two derivatives take
$$
 \mathcal O=(\partial_{+\dot+}\beta^1)(\partial_{+\dot-}\beta^2)\beta^3\beta^4 .
$$
For charges $q_1,\ldots,q_4$, the coefficient of
$(\partial_{+\dot-}\mathfrak c)(\partial_{+\dot-}^{\,3}\mathfrak c)
(\partial_{+\dot+}^{\,4}\mathfrak c)$, after extracting $\bar y(ig)^3/(32\pi^2)^3$, is
$$
 -\frac{q_1q_2(q_3-q_4)}{1728}=-\frac{1}{864}.
$$
Only the choices of central input $3,4$ survive, since two equal undifferentiated ghost arms give a symmetric coefficient. The two centre choices have opposite odd permutation signs. Conversion to the physical coefficient gives
$$
 (i\sqrt2)^4(-2)^3\frac{-\bar y(ig)^3}{864(32\pi^2)^3}
 =-\frac{i\bar y g^3}{27(32\pi^2)^3}.
$$
The independent compositions on $\mathcal O\mathfrak b$ have, in the order $Q_0Q_3,Q_1Q_2,Q_2Q_1,Q_3Q_0$, the following coefficients of the same three ghost jets multiplied on the left by $\beta^3$ and on the right by $\gamma_3$. After extracting $\bar y(ig)^4/(32\pi^2)^3$,
$$
 -\frac{37}{1440}-\frac{91}{1440}+\frac3{40}+\frac1{72}=0 .
$$
The script checks every output and tests a nonabelian adjoint quartic independently. For a single abelian vector, the order-one square on $\mathfrak b$ detects the cubic trace. Replacing the four charges by $(1,1,1,-3)$ produces $-24$ in the order $(\partial_{+\dot-}\mathfrak c)(\partial_{+\dot+}\mathfrak c)$ after extracting $(ig)^3/(32\pi^2)$.
