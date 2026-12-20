# Integrating a single cut with any input jets

[Weights](NETWORK.md) · [Implementation](cuts.py) · [Two independent charts](moments.py)

## 1. One denominator

Expand a polynomial in the fractions, including the polynomial coefficients of a marked weight in [NETWORK](NETWORK.md). The only new integrals have one factor $\alpha_j/\nu_j$. Its bidegree under independent rescalings of all $\alpha$ and all $\beta$ on this arm is $(0,-1)$. Use [the unnormalized exponential variables](../stage42/eft/PERIOD.md#4-exact-derivatives-of-every-order). In the factorial denominator for this $\beta$ simplex reduce the factorial argument by one. All other factorial denominators are unchanged.

Here are the numerator integrals on the marked arm, with the ordering by decreasing ratio of first to second coordinate. The same formula handles an ordinary chain by leaving out the extra variable $\beta_0$ of an arm. Write $p_i,q_i$ for the nonnegative powers of each ordered pair **before** multiplying by $\alpha_j/\nu_j$. The extra arm variable, when present, has power $h$. Below the letters $\alpha,\beta$ stand for the unnormalized positive variables. Change the selected pair and its neighbors as follows,
$$
\begin{array}{c|cc|c}
 &\alpha_i&\beta_i&\text{Jacobian}\\ \hline
 i=j&r x&r(1-x)&r\\
 i<j&xX_i+Y_i&(1-x)X_i&1-x\\
 i>j&xX_i&(1-x)X_i+Y_i&x .
\end{array}
$$
The domain is $0<x<1$ and $r,X_i,Y_i>0$. On the left order $Y_i/X_i$ decreasingly. On the right order $X_i/Y_i$ decreasingly. The exponent is minus the sum of $r$ and all $X_i,Y_i$, with $-\beta_0$ added for an arm. Put $S=r+\sum_{\substack{i\ne j\\\mathrm{other\ pairs}}}X_i$. Direct substitution gives
$$
 \frac{\alpha_j}{\nu_j}
 =
 \begin{cases}
  1/((1-x)S),&\text{ordinary chain},\\
  1/((1-x)S+\beta_0),&\text{arm with extra variable}.
 \end{cases}
$$

Expand the binomials by choosing $k_i$ copies of $x X_i$ out of $p_i$ on the left and $l_i$ copies of $(1-x)X_i$ out of $q_i$ on the right. The powers of $x$ and $1-x$, respectively, are
$$
\begin{aligned}
 A&=p_j+\sum_{\substack{i<j\\\mathrm{left\ pairs}}}k_i
       +\sum_{\substack{i>j\\\mathrm{right\ pairs}}}(p_i+1),\\
 B&=q_j+\sum_{\substack{i<j\\\mathrm{left\ pairs}}}(q_i+1)
       +\sum_{\substack{i>j\\\mathrm{right\ pairs}}}l_i .
\end{aligned}
$$
First omit the marked denominator. In each summand multiply the binomial coefficients by
$$
 (p_j+q_j+1)!\,\frac{A!B!}{(A+B+1)!}
$$
and by the two ordered exponential integrals of [Stage 42](../stage42/eft/period.py), with powers $(p_i-k_i,q_i+k_i)$ on the left and $(p_i+l_i,q_i-l_i)$ on the right. Include $h!$ for the extra variable if present.

To reinstate the denominator, scale $r$ and every $X_i$ by their common sum $S$. The ordering conditions are invariant under this scaling, including when the $Y_i$ are held fixed. Their normalized integrals separate from $S$. The power of $S$ including the Jacobian is $A+B+1$. Thus
$$
 e^{-S} S^{A+B+1}x^A(1-x)^B\,dS\,dx
 =e^{-u-v}u^A v^B\,du\,dv,
 \qquad u=xS,\quad v=(1-x)S .
$$
For a chain the factor $1/v$ divides the result by $B$. Every required term has $B>0$, since the leftmost selected fraction is always multiplied by its own second coordinate in [NETWORK §1](NETWORK.md#1-a-chain). For an arm the extra integral gives
$$
 \frac{1}{B!h!}\int_0^\infty\int_0^\infty
 \frac{e^{-v-\beta_0}v^B\beta_0^h}{v+\beta_0}\,dv\,d\beta_0
 =\frac{1}{B+h+1}.
$$
Use $v+\beta_0$ as radius. This proves the division in `pivot`. No expansion of a reciprocal in an infinite series is needed. Sum over all binomial choices and attach the unchanged other arms, the central measure and the factorial denominators. Finally divide by the loop number.

## 2. Closed form with only central and transfer powers

In addition to the central measure $\alpha_0$, take the powers $p_0'$ of $\alpha_0$ and $h_i$ of the transfer fractions $\beta_{i0}$. Let $d=n+2+p_0'$ be the radial shape of the common $\alpha$ simplex. On arm $i$ of length $m$ write $h=h_i$, with vertex labels $1\le j\le m$. The mean below divides an integral by the same moment with no marked weight. It is taken **before** division by $n$.
$$
\begin{aligned}
 \left\langle t_0\partial_{t_0}\log U\right\rangle
   &=n/d,\\
 \left\langle t_j\partial_{t_j}\log U\right\rangle
   &=1-\frac{2}{(m+1)(h+j+1)}
       \left(j+\frac{(h+1)(m-j+1)}d\right),\\
 \left\langle u_j\partial_{u_j}\log U\right\rangle
   &=\frac{(h+1)(m+1)+j(j-1)-(h+1)(m-j+1)(m-j+2)/d}
           {(m+1)(h+j)(h+j+1)} .
\end{aligned}
$$

The first line uses $\langle \alpha_0\rangle=(2+p_0')/d$. To prove the other two formulas take §1 with all paired powers zero. Then $u,v,\beta_0$ are independent unit-rate gamma variables of shapes $m-j+1,j,h+1$, respectively. This means the normalized density at shape $k$ is $e^{-x}x^{k-1}/(k-1)!$. In the normalized $S$ coordinates the mean of $r/S$ is $2/(m+1)$ and the mean of the sum of any whole side of $X_i/S$ is its number of slots divided by $m+1$. Ordering each side does not affect its sum.

The spoke subtraction in [NETWORK §2](NETWORK.md#2-a-potential-with-several-arms) has two parts. In unnormalized variables they are $(r/S)v/(v+\beta_0)$ and $(r/S)u\beta_0/(v+\beta_0)$. The latter has one extra $\alpha$ degree and therefore acquires $1/d$ on normalization. The means of $v/(v+\beta_0)$ and $\beta_0/(v+\beta_0)$ are $j/(h+j+1)$ and $(h+1)/(h+j+1)$. This proves the spoke result.

For the rail use
$$
 \left\langle (b_j-\beta_0a_j)\frac{\alpha_j}{\nu_j}\right\rangle
 =\frac{h+1+j(j-1)/(m+1)
      -(h+1)(m-j+2)(m-j+1)/((m+1)d)}
      {h+j+1}.
$$
Indeed the left group has $j-1$ slots, and the right group with the selected slot has shape $m-j+2$. To obtain the corresponding expression with $\alpha_{j-1}/\nu_{j-1}$, start with this formula at $j-1$ and add the preceding spoke subtraction. The numerator above is unchanged and the denominator becomes $h+j$. At $j=1$ this gives $1-m/d$ directly. Subtraction gives the rail formula. For $m=n$, $p_0'=h=0$ this reproduces both chain averages.
