# BMHV integral with one potential vertex

[Graph selection](REDUCTION.md) · [Colour and examples](COEFFICIENTS.md) · [Exact integral](period.py) · [Checks](check_period.py)

## 1. The variables

The starting graph is the spider in [Li, Liu and Chang, §7, equations eq-spider-qn-sources and eq-1-54](https://github.com/lbotao399-stack/All-loop-holomorphic-kernels/blob/ec86fe6e1cfb36a16fee973d70d6692fa3ca9068/main.tex#L3646-L3676).
Here the calculation uses the dimensionally continued propagator with one hatted cut. The changes of variables below give its projective measure and all the Taylor moments.

There is a spoke of resistance $t_0$ to the central vertex and a spoke $t_{ij}$ to vertex $j$ of arm $i$. Arm $i$ has $\ell_i\ge1$ vertices, numbered **outward** from the centre. The resistance from its preceding vertex is $u_{ij}$. The loop number is $n=\sum_{\substack{i\\\mathrm{arms}}}\ell_i$.
Write $p_0$ for the sum of outgoing central momenta, $p_i$ for the outgoing momentum at tip $i$. Inject current at the operator. The pairing of momenta below is the one of [Paper I](../../papers/I_dr_axiomatic/sections/s12b_fan.tex), $p_{+\dot a}q_+{}^{\dot a}$, with $\varepsilon^{\dot+\dot-}=1$ and the two dotted components $\dot+,\dot-$.

Use the original fan fractions $\alpha,\beta$, now one common simplex and one simplex per arm,

$$
\begin{gathered}
\alpha_0+\sum_{\substack{i,j\\\mathrm{arm\ vertices}}}\alpha_{ij}=1,
\qquad \beta_{i0}+\sum_{\substack{1\le j\le\ell_i\\\mathrm{arm}\ i}}\beta_{ij}=1,\qquad
\alpha,\beta>0,\\
\alpha_{i,j-1}\beta_{ij}-\alpha_{ij}\beta_{i,j-1}>0\qquad(2\le j\le\ell_i).
\end{gathered}
$$

The ordering starts at $j=2$. In particular there is no inequality between two different arms. The reduced central momentum of eq-spider-qn-sources is

$$
 y_{AB}^{\rm red}=p_0+\sum_{\substack{i\\\mathrm{arms}}}\beta_{i0}p_i .
$$

$A,B$ here name the potential and insertion vertices. On one arm suppress $i$, use $p_i$ at its tip and let

$$
 a_j=\sum_{\substack{j\le k\le\ell_i\\\mathrm{spokes\ on\ arm}\ i}}\alpha_{ik},\qquad
 b_j=1-\sum_{\substack{j\le k\le\ell_i\\\mathrm{spokes\ on\ arm}\ i}}\beta_{ik},
\qquad
 \nu_j=a_j\beta_j+b_j\alpha_j=a_jb_{j+1}-b_ja_{j+1}.
$$

Thus $a_{\ell_i+1}=0$, $b_{\ell_i+1}=1$, $b_1=\beta_{i0}$. The spoke and outward rail currents are

$$
\begin{aligned}
 q_{t_0}&=\alpha_0 y_{AB}^{\rm red},&
 q_{t_j}&=\alpha_j y_{AB}^{\rm red}+\beta_j p_i,&
 q_{u_j}&=-a_j y_{AB}^{\rm red}+b_jp_i .
\end{aligned}
$$

Indeed $q_{u_{j+1}}-q_{u_j}=q_{t_j}$ with $q_{u_{\ell_i+1}}=p_i$. At the centre $q_{t_0}-\sum_{\substack{i\\\mathrm{arms}}}q_{u_{i1}}=p_0$.

## 2. Inverse and Jacobian

With the common scale $\tau=t_0\alpha_0>0$, zero voltage around the elementary triangle reads $t_{j-1}q_{t_{j-1}}-t_jq_{t_j}+u_jq_{u_j}=0$, with $t_0q_{t_0}=\tau y_{AB}^{\rm red}$ at $j=1$. The two coefficient equations give

$$
\begin{aligned}
t_j\nu_j&=\tau\beta_{i0},&
u_1&=\frac{\tau\beta_1}{\nu_1},&
u_j&=\frac{\tau\beta_{i0}(\alpha_{j-1}\beta_j-\alpha_j\beta_{j-1})}
                  {\nu_{j-1}\nu_j}\quad(j\ge2).
\end{aligned}
$$

For the converse, set the insertion potential to zero. In the network with unit injection at the centre let $\tau$ be the central voltage and $\alpha$ the currents to ground (reverse the arrows in this auxiliary experiment). They are strictly positive by the discrete maximum principle and sum to one. Ground the centre as well and inject a unit at tip $i$. The fractions reaching the centre and the arm spokes are $\beta_{i0},\beta_{ij}$. They are positive and sum to one. Superposition after releasing the centre gives the displayed currents. The two coefficient equations then force the strict ordering. This proves bijectivity without a linear independence assumption on actual momenta.

The first Symanzik polynomial $U$ is the determinant of the cycle quadratic form for the $n$ rail momenta. Let $B$ be the incidence matrix of the rails on the $n+1$ interaction vertices. Its columns have $-1$ at the parent, $1$ at the child. With diagonal entries given by the indicated resistances,

$$
\begin{aligned}
 U&=\det\big(\operatorname{diag}(u)+ B^{\mathsf T}\operatorname{diag}(t)B\big)\\
 &=\left(\prod_{\substack{f\\\mathrm{lines}}}t_f\right)
 \det\big(\operatorname{diag}(1/t)+B\operatorname{diag}(1/u)B^{\mathsf T}\big)
 =\frac{\prod_{\substack{v\\\mathrm{spokes}}}t_v}
 {\tau\prod_{\substack{i\\\mathrm{arms}}}\beta_{i0}} .
\end{aligned}
$$

The product over lines includes the rails. In the grounded Laplacian on the second line, the central Schur complement is $1/\tau$. For arm $i$ the tip-to-centre current is the first-to-last inverse entry of the Dirichlet tridiagonal arm matrix divided by $u_{i1}$. Its corner cofactor is $\prod_{j=2}^{\ell_i}u_{ij}^{-1}$. Thus the arm determinant is $1/(\beta_{i0}\prod_{j=1}^{\ell_i}u_{ij})$.

Differentiate the two voltage equations in each triangle **in the independent basis of coefficients** $y_{AB}^{\rm red},p_i$. The derivative in the $a_j$ variables, up to sign, is the cycle quadratic form. The derivative in the $b_j$ variables is the same form with the central spoke resistance set to zero. Its determinant is $\alpha_0 U$ by the arm determinants above, or by the determinant lemma on the rank-one central term. The two systems are independent. At fixed $t_0$, the derivative in $(t_j,u_j)$ is block lower triangular, with absolute diagonal determinant $\nu_j$. Passing between the fractions and $(a,b)$ has unit Jacobian. Finally $\partial t_0/\partial\tau=1/\alpha_0$ at fixed fractions. This gives

$$
 \left|\det\frac{\partial(t,u)}{\partial(\tau,\alpha,\beta)}\right|
 =\frac{U^2}{\prod_{\substack{i,j\\\mathrm{arm\ vertices}}}\nu_{ij}} .
$$

## 3. Every line cut, including the central spoke

At vertex $v$ put $\theta_v^{\dot a}=dx_v^{-\dot a}$, zero at the insertion. The line from $v$ to $w$ uses the difference $dx_f^-=\theta_w-\theta_v$. Order the lines $t_0$, then adjacent pairs $(t_j,u_j)$ outward on each arm. For cut number $c$ replace its one-form $q_{f,+\dot a}dx_f^{-\dot a}$ by $d^2x_c^-$, take the coefficient of the ordered vertex volumes, and multiply by $(-1)^{c-1}$. Call this numerator $N_c$. With $c=1$ at the centre, both components there are used. Induct outwards. At each step the new determinant is

$$
 q_{t_j,+\dot a}q_{u_j,+}{}^{\dot a}
 =\nu_j(y_{AB}^{\rm red})_{+\dot a}p_{i,+}{}^{\dot a}.
$$

For two different cuts insert both two-forms. The product is zero by degree. Contract with the raised vertex potential whose difference on line $f$ is $t_f q_{f,+}{}^{\dot a}$, with the common sign chosen so contraction of $d^2x_f^-$ gives $t_f q_{f,+\dot a}dx_f^{-\dot a}$. Every ordinary one-form contracts to zero. The two surviving terms give $t_f N_c=t_c N_f$. Hence for every cut

$$
 \frac{N_c}{t_c}=
 \frac{\alpha_0}{\tau}
 \left(\prod_{\substack{i,j\\\mathrm{arm\ vertices}}}\nu_{ij}\right)
 \prod_{\substack{i\\\mathrm{arms}}}
 \big((y_{AB}^{\rm red})_{+\dot a}p_{i,+}{}^{\dot a}\big)^{\ell_i}.
$$

Each factor uses its own dotted contraction. A derivative at an input acts by the corresponding spoke momentum. Two holomorphic Gaussian fluctuations never pair because $\varepsilon_{++}=0$.

For $d=4-2\epsilon$, $2n+1$ denominators and $\Delta=\sum_{\substack{f\\\mathrm{lines}}}t_fq_f^2$ at the stationary currents, Gaussian integration of the numerator $-\hat q_c^2$ on line $c$ gives

$$
 \frac{U^{-d/2}}{(4\pi)^{nd/2}}
 \left[\epsilon\Gamma(n\epsilon)\partial_{t_c}\log U\,\Delta^{-n\epsilon}
 -\Gamma(1+n\epsilon)\hat q_c^2\Delta^{-1-n\epsilon}\right].
$$

Here the second term uses the stationary external hats. The first term uses $-\hat g^m{}_m/2=\epsilon$ and the diagonal cycle covariance $\partial_{t_c}\log U$. Differentiate before fixing scale. Summing uses $\sum_{\substack{c\\\mathrm{cuts}}}t_c\partial_{t_c}\log U=n$. The homogeneous integral in $\tau$ with the Feynman delta function is one. On $\tau=1$ the scalar density is therefore

$$
 \frac{\Gamma(1+n\epsilon)}{(4\pi)^{nd/2}}\,
 U^\epsilon\Delta^{-n\epsilon}
 \left(1-\frac{\sum_{\substack{c\\\mathrm{cuts}}}t_c\hat q_c^2}{\Delta}\right)
 \alpha_0
 \prod_{\substack{i\\\mathrm{arms}}}
 \big((y_{AB}^{\rm red})_{+\dot a}p_{i,+}{}^{\dot a}\big)^{\ell_i}
 \ d^n\alpha\,\prod_{\substack{i\\\mathrm{arms}}}d^{\ell_i}\beta_i .
$$

For real Euclidean data with nonzero total injected momentum the hat ratio is between zero and one. In the positive simplices $\nu_j\ge\alpha_j\beta_j$ and $\nu_j\le1$ since $a_j,b_{j+1}\le1$. Each $t_j\ge\beta_{i0}$ and $t_0\ge1$. Cauchy–Schwarz bounds $\Delta$ below by the squared total injection times $\min_i\beta_{i0}/(n+1)$. The inverse formulas bound $U,\Delta$ above and $U$ below by constants times monomials in the positive fractions with finite integer exponents. Currents are bounded. Thus a sufficiently small disk about zero has an integrable majorant given by a product of simplex fractions to powers strictly greater than $-1$. The individual Euler shares lie in $[0,1]$ by multilinearity and positivity of $U$. This justifies the finite Laurent coefficient, followed by projection of the external hats. Local polynomial coefficients extend to exceptional momenta.

The remaining measure is $\alpha_0\,d^n\alpha\prod_i d^{\ell_i}\beta_i$. The factor from ordered physical vertices and lines is $2^{-n}$, giving $(32\pi^2)^{-n}$ as in [the reduction](REDUCTION.md).

## 4. Exact derivatives of every order

Let $p_0',p_{ij}',q_{ij}',h_i$ be nonnegative powers of $\alpha_0,\alpha_{ij},\beta_{ij},\beta_{i0}$ respectively in a monomial of the expanded polynomial. Primes distinguish powers from momenta. On each arm put $F_{\ell_i+1}=1$ and integrate backwards,

$$
 F_j(x)=(p_{ij}'+q_{ij}'+1)!\int_0^x
 t^{p_{ij}'}(1-t)^{q_{ij}'}F_{j+1}(t)\,dt .
$$

Including the central measure factor, the moment is

$$
\boxed{
 \frac{(p_0'+1)!}{(n+1+p_0'+\sum_{\substack{i,j\\\mathrm{arm\ vertices}}}p_{ij}')!}
 \prod_{\substack{i\\\mathrm{arms}}}
 \frac{h_i!\,F_1(1)}{(\ell_i+h_i+\sum_{\substack{1\le j\le\ell_i\\\mathrm{arm}\ i}}q_{ij}')!}.}
$$

To prove it, replace simplex coordinates by independent positive variables with weight $e^{-u}du$ and normalize by each simplex total. The ordering is homogeneous in each total. Integrating the totals supplies the factorial denominators. For each paired variable put $u=rt$, $v=r(1-t)$. The Jacobian is $r$, the radial integral is $(p'+q'+1)!$, and $1>t_1>\cdots>t_{\ell_i}>0$. The unpaired variables supply exactly $(p_0'+1)!\prod_i h_i!$.

In particular at fixed $\beta_{i0}$ powers alone the moment is
$$
 \frac{1}{(n+1)!}\prod_{\substack{i\\\mathrm{arms}}}
 \frac{h_i!}{\ell_i!(\ell_i+h_i)!}.
$$

The source-transfer fractions of eq-spider-zero-displacement in Li, Liu and Chang give the same factor since
$\prod_{j=1}^{\ell_i}\int_0^1 t^{\ell_i-j+h_i}\,dt=h_i!/(\ell_i+h_i)!$.
Their tip-first determinant differs by $(-1)^n$ from the centre-first one, cancelled by the sign in eq-spider-supercharge. The derivatives above retain every spoke displacement.

For three unit arms and zero free central legs set $x=p_{2,+\dot a}p_{3,+}{}^{\dot a}$, $y=p_{3,+\dot a}p_{1,+}{}^{\dot a}$, $z=p_{1,+\dot a}p_{2,+}{}^{\dot a}$. Integrating the central simplex and writing the three remaining $\beta_{i0}$ as $u,v,w$ gives

$$
 \frac{1}{24}\int_{[0,1]^3}
 (yw-zv)(zu-xw)(xv-yu)\,du\,dv\,dw
 =\frac{(x-y)(y-z)(z-x)}{144}.
$$

This polynomial is symmetric under exchange of tip **momenta**. Three identical odd outputs therefore kill this undecorated coefficient. The derivative test in [COEFFICIENTS.md](COEFFICIENTS.md) survives.
