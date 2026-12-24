# Quadratic curvature cycles in pure SYM at every power of the coupling

This note uses the conventions of Paper I for the [classical differential](../../papers/I_dr_axiomatic/sections/s03_definitions.tex), the [one-loop glueball calculation](../../papers/I_dr_axiomatic/sections/s06_glueball.tex) and the [derivative kernel](../../papers/I_dr_axiomatic/sections/s08_allorders.tex). The only one-loop input for the descendants is the undifferentiated glueball result in Paper I, including its choice of representative. We work with local operators at a point and retain total derivatives.

For each simple factor at nonzero or formal coupling, the kernel of $s_0$ on quadratic colour singlets made from ordinary holomorphic jets of $\tilde f_{++}$ consists precisely of the total derivatives of $\kappa_{AB}\tilde f_{++}{}^A\tilde f_{++}{}^B$. The same statement holds for the span of products of two fully symmetrized covariant jets. On these cycles the physical one-loop answer ends at $g^4$ for **every** derivative count. The first discrepancy with the symmetrized output in Paper I, Section 7, occurs at two derivatives on shell. Its coefficient is $1/6$ in the $Q_-$ primitive below, with the full factor $2C_2(\mathfrak g)\alpha_g$ outside.

The statement concerns these two spaces of inputs separately. Additional letters, unsymmetrized commutators treated as independent terms, and open colours require separate analysis. In particular, gauge invariance of a product of covariant derivatives does not suffice to define $d_1$ on it.

## 1. Which pairs are cycles?

Use Paper I's $\alpha_g=g^2/(8\pi^2)$, $\tilde f_{++}{}^A=f_{++}{}^A+2i\kappa^{AB}\lambda^{\ddagger-}{}_B$ and $C_{ABC}=\kappa_{AD} C^D{}_{BC}$. The dimension of the regulator remains $d$. Below $r=m+n$ is a nonnegative derivative count. Multi-indices $I,J$ count the $\dot+,\dot-$ slots, with $I!=I_{\dot+}!I_{\dot-}!$, $\partial_+^I=\partial_{+\dot+}^{I_{\dot+}}\partial_{+\dot-}^{I_{\dot-}}$ and $e_{\dot b}$ one slot of type $\dot b$. Take formal power series in $g$, or fixed $g\ne0$.

Fix the total multi-index $K$. Since the two curvature letters commute, write the coefficients of a quadratic singlet symmetrically as $a_{IJ}=a_{JI}$, summing over ordered pairs,

$$
\mathcal O=\sum_{I+J=K} a_{IJ}\,\kappa_{AB}
  (\partial_+^I\tilde f_{++})^A(\partial_+^J\tilde f_{++})^B .
$$

Paper I's equation for $s_0\tilde f_{++}$ gives

$$
s_0(\partial_+^I\tilde f_{++})^A
=g C^A{}_{BC}\sum_{L\le I}\binom IL
  (\partial_+^L\mathfrak c)^B(\partial_+^{I-L}\tilde f_{++})^C .
$$

The $L=0$ terms cancel by invariance of $\kappa$. The terms with a single derivative on the ghost, after interchanging the two letters in the second contribution, are

$$
2g\sum_{\dot b}\sum_{I+J=K-e_{\dot b}}
(I_{\dot b}+1)a_{I+e_{\dot b},J}\,
 C_{ABC}(\partial_{+\dot b}\mathfrak c)^B
 (\partial_+^I\tilde f_{++})^C(\partial_+^J\tilde f_{++})^A .
$$

The two curvature jets can be chosen independently for $I\ne J$ using the antifield jets at $V=0$. Interchanging $I,J$ reverses the colour tensor. Since a simple factor has a nonzero structure constant, vanishing requires

$$
(I_{\dot b}+1)a_{I+e_{\dot b},J}=(J_{\dot b}+1)a_{I,J+e_{\dot b}} .
$$

For $I=J$ this equality already follows from symmetry. Multiplication by $I!J!$ gives

$$
(I+e_{\dot b})!J!\,a_{I+e_{\dot b},J}
=I!(J+e_{\dot b})!\,a_{I,J+e_{\dot b}} .
$$

Moving one slot at a time reaches $(K,0)$ from every split. Thus

$$
a_{IJ}=\frac{K!}{I!J!}\,a_{K,0},
\qquad
\mathcal O=a_{K,0}\partial_+^K(\kappa_{AB}\tilde f_{++}{}^A\tilde f_{++}{}^B).
$$

These coefficients suffice for all higher ghost jets because $[s_0,\partial]=0$ and the undifferentiated singlet is closed.

For the covariant version, the two terms with $\partial\mathfrak c$ cancel between the differentiated letter and the connection. In detail,

$$
\begin{aligned}
s_0(\nabla_{+\dot b}\tilde f_{++})^A
={}& g C^A{}_{BC}(\nabla_{+\dot b}\mathfrak c)^B \tilde f_{++}{}^C
+g C^A{}_{BC}\mathfrak c^B(\nabla_{+\dot b}\tilde f_{++})^C\\
&-g C^A{}_{BC}\big[(\nabla_{+\dot b}\mathfrak c)^B+2\bar\lambda_{\dot b}{}^B\big]\tilde f_{++}{}^C .
\end{aligned}
$$

Set the ghost and all connection jets to zero, take constant $\bar\lambda$ and leave the antifield jets free. Each occurrence of $\nabla_{+\dot b}$ inside a symmetrized jet then gives $-2g C^A{}_{BC}\bar\lambda_{\dot b}{}^B$ acting on the remaining jet of colour $C$. This replaces $\partial_{+\dot b}\mathfrak c$ by $-2\bar\lambda_{\dot b}$ in the same recurrence. Sufficiency follows from the exact Leibniz identity for any even spinor $w$,

$$
\begin{aligned}
&(w\cdot\partial_+)^r(\kappa_{AB}\tilde f_{++}{}^A\tilde f_{++}{}^B)\\
&=\sum_{j=0}^r\binom rj\,\kappa_{AB}
 \big((w\cdot\nabla_+)^j\tilde f_{++}\big)^A
 \big((w\cdot\nabla_+)^{r-j}\tilde f_{++}\big)^B .
\end{aligned}
$$

Taking coefficients of $w$ restores the two independent dotted directions. For example,

$$
s_0\!\left[\kappa_{AB}(\nabla_{+\dot+}\tilde f_{++})^A
(\nabla_{+\dot+}\tilde f_{++})^B\right]
=4g C_{ABC}(\nabla_{+\dot+}\tilde f_{++})^A\tilde f_{++}{}^B\bar\lambda_{\dot+}{}^C .
$$

This is generically nonzero. At two $\dot+$ slots the cycle has the split coefficients $1,2,1$.

Apply the argument independently to each simple summand. Invariant bilinear forms between different simple summands, or between a simple summand and the centre, vanish by invariance and $[\mathfrak g_i,\mathfrak g_i]=\mathfrak g_i$. In the free centre all pairs of jets are closed and the interaction contribution vanishes. At strictly $g=0$ the recurrence imposes no constraint and this one-loop term vanishes.

## 2. Translation of the BMHV insertion

Use the derivative-compatible prescription of Paper I. A derivative on the entire insertion differentiates its distribution in the insertion point. Smearing and moving the derivative onto the test function gives the same identity on contact terms. The $u$-lift commutes with this differentiation. Pole extraction is coefficientwise in $\epsilon$, and both the action counterterm bracket and the integrated bulk defect commute with differentiation in the marked point. Choose the finite composite terms on descendants by differentiating their parent, as in Paper I, Section 7. Thus

$$
[s_1,\partial_{+\dot b}]=0,\qquad
\begin{aligned}
s_1\partial_+^K(\kappa_{AB}\tilde f_{++}{}^A\tilde f_{++}{}^B)
={}&2C_2(\mathfrak g)\alpha_g\,\partial_+^K
 \big[\kappa_{AB}(\nabla_{+\dot a}\tilde f_{++})^A\bar\lambda^{\dot a B}\big]\\
&+s_0\partial_+^K\mathcal B_{\rm glue}^{(1)} .
\end{aligned}
$$

Here $\mathcal B_{\rm glue}^{(1)}$ is the primitive in Paper I, Appendix A, equation labelled `s07:eq:bglue`. An operator redefinition changes the result on cycles only by an $s_0$ boundary. The physical representative in the same prescription is

$$
\boxed{Q_1\partial_+^K(\kappa_{AB}f_{++}{}^Af_{++}{}^B)
=2C_2(\mathfrak g)\alpha_g\partial_+^K
 [\kappa_{AB}(\nabla_{+\dot a} f_{++})^A\bar\lambda^{\dot a B}].}
$$

The three powers follow directly from

$$
\begin{aligned}
(\nabla_{+\dot a}f_{++})^A
={}&\partial_{+\dot a}\partial_{+\dot b}V_+{}^{\dot b A}\\
&+gC^A{}_{BC}\left[
 \tfrac12(\partial_{+\dot a}V_{+\dot b}{}^B)V_+{}^{\dot b C}
 +\tfrac12 V_{+\dot b}{}^B\partial_{+\dot a}V_+{}^{\dot b C}
 +V_{+\dot a}{}^B\partial_{+\dot b}V_+{}^{\dot b C}\right]\\
&+\tfrac{g^2}{2}C^A{}_{BC} C^C{}_{DE}
 V_{+\dot a}{}^B V_{+\dot b}{}^D V_+{}^{\dot b E}.
\end{aligned}
$$

The outer $\partial_+^K$ adds no powers of $g$. Individual ordered covariant terms can have larger powers before the sum over input splits.

The two-letter term predicted by Paper I, Section 7, is the symmetrization of this translated kernel. Indeed on the input sum $\partial_{x',+}+\partial_{x'',+}$ acts as $\partial_{x_1,+}+\partial_{x_2,+}$, since $(1-r_1)+r_1=(1-r_1-r_2)+(r_1+r_2)=1$. Each colour contraction gives $-C_2(\mathfrak g)$, each ghost replacement gives $-2\bar\lambda$, the two orientations agree after the dotted contraction and $\int_{R_1}1=1/2$. The resulting coefficient is $2C_2(\mathfrak g)\alpha_g$.

## 3. Exact difference from symmetrizing the outputs

Take all $r$ derivative slots in the $\dot+$ direction. A change of dotted spinor frame and polarization in $w$ recover arbitrary slots. The conventions $\varepsilon^{\dot+\dot-}=1$, $\varepsilon_{\dot+\dot-}=-1$ imply

$$
\begin{aligned}
(\nabla_{+\dot a}\tilde f_{++})^A\bar\lambda^{\dot a B}
&=(\nabla_{+\dot+}\tilde f_{++})^A\bar\lambda_{\dot-}{}^B
 -(\nabla_{+\dot-}\tilde f_{++})^A\bar\lambda_{\dot+}{}^B,\\
\nabla_{+\dot a}\bar\lambda^{\dot a}
&=\nabla_{+\dot+}\bar\lambda_{\dot-}-\nabla_{+\dot-}\bar\lambda_{\dot+},\\
([\nabla_{+\dot+},\nabla_{+\dot-}]X)^A&=g C^A{}_{BC}f_{++}{}^B X^C .
\end{aligned}
$$

For $j+s=r$ the translation in Section 2 gives the following term with coefficient $\binom rj$ inside the common factor $2C_2(\mathfrak g)\alpha_g$,

$$
\kappa_{AB}\Big[
 (\nabla_{+\dot+}^{j+1}\tilde f_{++})^A(\nabla_{+\dot+}^s\bar\lambda_{\dot-})^B
 -(\nabla_{+\dot+}^j\nabla_{+\dot-}\tilde f_{++})^A(\nabla_{+\dot+}^s\bar\lambda_{\dot+})^B
\Big].
$$

Paper I, Section 7, symmetrizes the first gaugino over $s+1$ slots, including its own index, and the second curvature over $j+1$ derivative slots. Subtraction of these two symmetrizations yields the following identities. Empty sums and terms with a zero multiplier and a negative derivative count are omitted.

$$
\begin{aligned}
&\nabla_{+\dot+}^j\nabla_{+\dot-}\tilde f_{++}
-\frac1{j+1}\sum_{a=0}^j
 \nabla_{+\dot+}^a\nabla_{+\dot-}\nabla_{+\dot+}^{j-a}\tilde f_{++}\\
&=\frac1{j+1}\sum_{a=0}^{j-1}\sum_{i=a}^{j-1}
 \nabla_{+\dot+}^i[\nabla_{+\dot+},\nabla_{+\dot-}]
 \nabla_{+\dot+}^{j-1-i}\tilde f_{++}\\
&=\frac1{j+1}\sum_{i=0}^{j-1}(i+1)
 \nabla_{+\dot+}^i[\nabla_{+\dot+},\nabla_{+\dot-}]
 \nabla_{+\dot+}^{j-1-i}\tilde f_{++},
\end{aligned}
$$

$$
\begin{aligned}
&\nabla_{+\dot+}^s\bar\lambda_{\dot-}
-\frac{\nabla_{+\dot+}^s\bar\lambda_{\dot-}+
 \sum_{a=0}^{s-1}\nabla_{+\dot+}^a\nabla_{+\dot-}\nabla_{+\dot+}^{s-1-a}\bar\lambda_{\dot+}}{s+1}\\
&=\frac{s}{s+1}\nabla_{+\dot+}^{s-1}(\nabla_{+\dot a}\bar\lambda^{\dot a})
+\frac1{s+1}\sum_{a=0}^{s-1}\sum_{i=a}^{s-2}
 \nabla_{+\dot+}^i[\nabla_{+\dot+},\nabla_{+\dot-}]
 \nabla_{+\dot+}^{s-2-i}\bar\lambda_{\dot+}\\
&=\frac{s}{s+1}\nabla_{+\dot+}^{s-1}(\nabla_{+\dot a}\bar\lambda^{\dot a})
+\frac1{s+1}\sum_{i=0}^{s-2}(i+1)
 \nabla_{+\dot+}^i[\nabla_{+\dot+},\nabla_{+\dot-}]
 \nabla_{+\dot+}^{s-2-i}\bar\lambda_{\dot+}.
\end{aligned}
$$

There is only one $\dot-$ slot per monomial. A single commutator consumes it, so no second commutator occurs at any $r$. These formulas compare representatives before any equations of motion. They already determine every three-letter term on the cycles in Section 1.

## 4. A primitive in the full BV algebra

The difference **translation minus symmetrized lift** in Section 3, summed with $\binom rj$ and including the common one-loop factor, is

$$
\boxed{\begin{aligned}
&2C_2(\mathfrak g)\alpha_g\, s_0\sum_{p=0}^r\binom rp
  \big((w\cdot\nabla_+)^p\tilde f_{++}\big)^A\\
&\quad\times\left[
 \frac{p(r-p)}8\left(\frac1{p+2}+\frac1{r-p+2}\right)
  \big((w\cdot\nabla_+)^{r-p}\tilde f_{++}\big)_A
 +\frac{ip}{r-p+2}
  \big((w\cdot\nabla_+)^{r-p}\lambda^{\ddagger-}\big)_A
 \right].
\end{aligned}}
$$

Here $s_0$ acts on the whole sum of products. This equality holds off shell with ghosts and antifields retained. The operator $\partial_+^K\mathcal B_{\rm glue}^{(1)}$ from Section 2 is separate. The proof below keeps the physical curvature in the commutator distinct from the completed curvature in the differentiated slot.

### Coefficients of the translated answer

Work in the same dotted frame as Section 3. The divergence term has $p=j+1$, $s=r-p+1$. Its coefficient multiplying
$(\nabla_{+\dot+}^p\tilde f_{++})^A[\nabla_{+\dot+}^{r-p}(\nabla_{+\dot a}\bar\lambda^{\dot a})]_A$
is

$$
\binom r{p-1}\frac{r-p+1}{r-p+2}
=\binom rp\frac{p}{r-p+2}.
$$

For the two commutator sums, collect the following monomials for nonnegative $p+q+l=r-1$,

$$
g C_{ABC}
 (\nabla_{+\dot+}^p\tilde f_{++})^A
 (\nabla_{+\dot+}^q f_{++})^B
 (\nabla_{+\dot+}^l\bar\lambda_{\dot+})^C .
$$

When the commutator acts on the gaugino the colour is already in this order. For the curvature term the minus sign in Section 3 cancels the minus from $C_{CBA}=-C_{ABC}$. Of the $i$ outer derivatives in each commutator sum, $q$ hit $f_{++}$. Their multiplicity adds up to

$$
\sum_{i=q}^a(i+1)\binom iq
=(q+1)\sum_{i=q}^a\binom{i+1}{q+1}
=(q+1)\binom{a+2}{q+2}.
$$

For the gaugino term $j=p-1$, $s=q+l+2$, $a=q+l$. For the curvature term $j=p+q+1$, $s=l$, $a=p+q$. The coefficients, respectively, are

$$
\begin{aligned}
\binom r{p-1}\frac{q+1}{q+l+3}\binom{q+l+2}{q+2}
&=\frac{r!}{p!q!(l+1)!}\frac{p(l+1)}{(q+2)(r-p+2)},\\
\binom rl\frac{q+1}{p+q+2}\binom{p+q+2}{q+2}
&=\frac{r!}{p!q!(l+1)!}\frac{l+1}{q+2}.
\end{aligned}
$$

The first term is absent for $p=0$. The second includes $p=0$, which matters for the antifield terms. Their sum reads

$$
\begin{aligned}
\frac{r!}{p!q!(l+1)!}\frac{(l+1)(r+2)}{(q+2)(r-p+2)}
&=\frac{r!}{p!q!(l+1)!}
 \left[\frac{r-q}{q+2}-\frac p{r-p+2}\right],\\
(r-q)(r-p+2)-p(q+2)&=(r-p-q)(r+2)=(l+1)(r+2).
\end{aligned}
$$

### Variation of the primitive

For an even adjoint $X$ equal to $\tilde f_{++}$ or $\lambda^{\ddagger-}$ with its colour index raised, differentiating the connection gives

$$
\begin{aligned}
s_0(\nabla_{+\dot+}^j X)^A
={}&g C^A{}_{BC}\mathfrak c^B(\nabla_{+\dot+}^j X)^C\\
&+(\nabla_{+\dot+}^j)^A{}_D(s_0 X^D-g C^D{}_{BE}\mathfrak c^B X^E)\\
&+2g C^A{}_{BC}\sum_{l=0}^{j-1}\binom j{l+1}
 (\nabla_{+\dot+}^{j-1-l} X)^B(\nabla_{+\dot+}^l\bar\lambda_{\dot+})^C .
\end{aligned}
$$

The last sign comes from $-2g C^A{}_{CB}=2g C^A{}_{BC}$. The $l$ gaugino derivatives can come from $i$ slots outside the varied connection, giving $\sum_{i=l}^{j-1}\binom il=\binom j{l+1}$. The ghost rotations on the two factors cancel. Paper I, Section 6, gives

$$
\begin{aligned}
s_0\tilde f_{++}{}^A-g C^A{}_{BC}\mathfrak c^B\tilde f_{++}{}^C&=0,\\
s_0\lambda^{\ddagger-A}-g C^A{}_{BC}\mathfrak c^B\lambda^{\ddagger-C}
&=-i(\nabla_{+\dot a}\bar\lambda^{\dot a})^A.
\end{aligned}
$$

Thus $i(-i)=1$ gives precisely the divergence coefficient above. To check the commutators, use

$$
f_{++}{}^B=\tilde f_{++}{}^B-2i\lambda^{\ddagger-B},
\qquad
\binom rp\binom{r-p}{l+1}=\frac{r!}{p!q!(l+1)!}.
$$

* **Second slot $\lambda^{\ddagger-}$.** Varying a connection on the antifield gives the first coefficient below. Varying one on the curvature gives the second with the reversed colour order. Its original split had $r-q$ derivatives on the curvature and $q$ on the antifield. The sum is

$$
\begin{aligned}
2i\binom rp\frac p{r-p+2}\binom{r-p}{l+1}
-2i\binom rq\frac{r-q}{q+2}\binom{r-q}{l+1}
=-2i\frac{r!}{p!q!(l+1)!}
\left[\frac{r-q}{q+2}-\frac p{r-p+2}\right].
\end{aligned}
$$

* **Second slot $\tilde f_{++}$.** Now the primitive's coefficient is symmetric in the two curvature slots. Varying either produces the same contribution upon relabelling, hence

$$
2\cdot 2\binom rp\frac{p(r-p)}8
\left(\frac1{p+2}+\frac1{r-p+2}\right)\binom{r-p}{l+1}
=\frac{r!}{p!q!(l+1)!}\frac{p(r-p)}2
\left(\frac1{p+2}+\frac1{r-p+2}\right).
$$

Subtract this last coefficient from the commutator coefficient, keeping the common factorial outside. The difference is symmetric in $p,q$,

$$
\begin{aligned}
&\frac{r-q}{q+2}-\frac p{r-p+2}
 -\frac{p(r-p)}2\left(\frac1{p+2}+\frac1{r-p+2}\right)\\
&=\frac{r-q}{q+2}-\frac p2-\frac{p(r-p)}{2(p+2)}
=\frac{2(r-q)(p+2)-p(r+2)(q+2)}{2(p+2)(q+2)}\\
&=\frac{4r-4p-4q-pq(r+4)}{2(p+2)(q+2)} .
\end{aligned}
$$

Its contraction with $C_{ABC}(\nabla_{+\dot+}^p\tilde f_{++})^A(\nabla_{+\dot+}^q\tilde f_{++})^B$ vanishes in the sum. This proves the boxed identity without taking a quotient by the equations of motion.

## 5. First physical discrepancy

In the physical projection $\mathfrak c=\Phi^\ddagger=0$ the mixed part of the primitive contributes only the divergence and its covariant derivatives, which vanish on shell. For $r=0,1$ the purely curvature primitive vanishes. For $r=2$ it has a single split,

$$
\binom21\frac{1\cdot1}8\left(\frac13+\frac13\right)=\frac16 .
$$

The on-shell difference at this order is therefore

$$
\begin{aligned}
&\frac{2C_2(\mathfrak g)\alpha_g}{6}\,
 Q_-\left[\kappa_{AB}(\nabla_{+\dot+}f_{++})^A
 (\nabla_{+\dot+}f_{++})^B\right]\\
&=2C_2(\mathfrak g)\alpha_g\,\frac{2g}{3}
 C_{ABC}(\nabla_{+\dot+}f_{++})^Af_{++}{}^B\bar\lambda_{\dot+}{}^C .
\end{aligned}
$$

Indeed $Q_- f_{++}=-2\nabla_{+\dot a}\bar\lambda^{\dot a}$ and $Q_-V_{+\dot+}=-2\bar\lambda_{\dot+}$ give two equal contributions of $2g$ to the colour contraction. In the full commutator sum at $r=2$, $(p,q,l)=(1,0,0),(0,1,0)$ give $4/3$ and $2/3$ with opposite colour order, and $(0,0,1)$ vanishes in the physical projection. The resulting $2/3$ shows why equality of classes allows a nonzero three-letter contribution in the translated representative.

Run [check_descendants.py](check_descendants.py) with Python 3 for finite checks. The proof for arbitrary $r$ is the coefficient identity in Section 4.
