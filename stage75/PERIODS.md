# Why only three dilogarithm combinations occur

[Integral and subtractions](INTEGRAL.md) · [Rational primitive evaluator](rectangle.py) · [Independent residue extraction](reduce.py)

## 1. Reduction to the two axes

Take $H=x+y$ as in [the Gaussian calculation](INTEGRAL.md#1-coordinates-and-gaussian). After the fraction integrals a term has the form
$$
 \frac{x^a y^b}{H^e(1+H)^d},\qquad 0<x<X,\quad 0<y<Y .
$$
The factors in [§3](INTEGRAL.md#3-singular-faces-and-subtractions) give $a,b\ge-1$. Before adding a possible contact $a+b-e\ge-2$. After adding it on the common region $a+b-e\ge-1$. The endpoint pairs are $(1/2,1/2)$, $(1/2,1)$, $(1/3,1)$ and their exchanges.

If $a,b\ge0$ fix $H$ and integrate the polynomial in $x$ between $\max(0,H-Y)$ and $\min(X,H)$. This leaves rational primitives with poles only at $0,-1$. The endpoints $X,Y,X+Y$ and their translates by one involve only the primes $2,3,5,7$. Thus these integrals use the first five columns in [the table](README.md#1-read-one-matrix-entry).

For $a=-1$ expand $y^b=(H-x)^b$ for $b\ge0$. Only $H^b/x$ still needs consideration. Exchange $x,y$ for $b=-1$, and use $1/(xy)=(1/x+1/y)/H$ for $a=b=-1$. The remaining terms are
$$
 \frac{f(H)}x+\frac{g(H)}y,\qquad
 f(H)=\left.x\,(\text{density})\right|_{x=0,\ y=H},\qquad
 g(H)=\left.y\,(\text{density})\right|_{y=0,\ x=H}.
$$
Each rational coefficient has at most a simple pole at zero. At $-1$ retain only the simple partial fraction. Indeed integrating a polynomial or $(1+H)^{-j}$ with $j>1$ in the other variable gives a rational function, leaving only rational numbers and single logarithms. The lower subtraction with $\log\min_i\zeta_i$ has the same property except for its constant angular coefficient multiplying $\log X$ or $\log Y$ as calculated in [INTEGRAL §3](INTEGRAL.md#3-singular-faces-and-subtractions).

## 2. Which simple fractions remain?

The next table gives all possibilities, up to rational coefficients determined by the input. A cut in path $B$ of the fan exchanges $x,y$. For an ordinary middle cut use the short minus contact value in the same rectangle.

| Shape and cut | Axis terms with simple poles |
|---|---|
| Fan, $c=1$, separate mark | $1/(x(1+H))$, $1/(y(1+H))$ |
| Fan, $c=3$, separate mark | $1/(yH(1+H))$ on the short rectangle, its negative on the contact rectangle |
| Cubic bubble, $c=4$, separate mark | $1/(xH(1+H))$ on the short rectangle, its negative on the contact rectangle |
| All other cases | 0 |

Here is a degree proof valid at every jet order. For a rational function of $H$ use numerator degree minus denominator degree. If this degree is at most $-2$, the two simple partial-fraction coefficients sum to zero by expansion at infinity. For an integrated free middle line substitute $u=v/(1+H)$. This contributes degree $-1$ from $du$. A free fraction integrated from $H$ to $1-H$ has degree at most one after affine substitution, and its measure has degree one.

* **Fan, cut in $A$.** The $x$ pole is absent. For a mark in the same pair use either the factor $z$ at $c=0$ or the zero at $(\rho,z)=(0,1)$ for $c=3$. For the $y$ pole take $\rho=1$ with $z=\sigma H$ or $1-\sigma H$ and $0\le w\le1$. The plus means are $(1-uz,(1-u)w)$ and $(uz,uw)$, of degree at most zero. The covariance after removing $H$ is divisible by $u$. A mark on $A$ has fraction divided by $H$, of degree at most zero. A mark on $C$ replaces $u$ by $(1-u)/H$. For a mark on $B$ divide $G$ by $1-\rho$ before setting $\rho=1$ and include $1/H$. The resulting derivative of $G$ in $\rho$ can raise the degree by at most one. Differentiating a mean brings a factor of degree at most one, multiplied by the original covariance of degree $-1$. Thus $g(H)$ has degree at most $-2$ in every case. At zero only $c=3$ with a separate mark allows a pole, since $z=0$ annihilates a spoke contact. Its coefficient is obtained at $z=1$ on both rectangles, with opposite signs.
* **Cubic bubble, cut in $A$.** The $y$ pole is excluded by $1-\rho$ on a marked parallel spoke. For a separate mark the possible $x$ residue has one factor $1/H$, from $\rho/x$ or from the marked parallel spoke. The remaining fractions at $x=0$ are bounded independently of $H$. The middle integral has degree at most $-1$. A spoke or middle-vertex cut has the factor $z$ or $w-z$ and gives zero at $x=0$. At $c=4$ the residue at $H=0$ is the same on the two rectangles before the contact sign. A boundary gives no pole since $G$ contains $\rho$.
* **Middle cut.** For a fan boundary the factor $H/(xy)$ leaves $(1+H)^{-2}G$ on either axis at $u=1/(1+H)$. One fraction ranges from $H$ to $1-H$ and the other ranges from zero to one. At $\rho=1$ the means above have degree at most zero. At $\rho=0$ the means are $(1-z,0)$ and $(uz,uw)$ with $w$ the varying fraction. At both endpoints $M^{ij}$ contains $u$. The face has degree at most $-2$ and no pole at zero. For a separate mark on $A$, factor $\rho$ from $G$. The short term on either axis has the additional factor of the marked fraction divided by $H$ and uses $G/\rho$. At $\rho=0$ use the derivative estimate of the first case. At $\rho=1$ the fraction grows by at most one degree. The result still has degree at most $-2$. The contact is a polynomial divided by $H$. Its pole at zero cancels the short pole, leaving only the simple partial fraction at $-1$. A mark on $B$ follows by exchange. For the cubic bubble only $x=0$ is possible, with no growing angular variable. The separate mark has $\rho(1-\rho)(1-u)$, so its contact vanishes and $1-u$ removes the zero pole. The boundary has $\rho$. Both short terms have degree at most $-2$.
* **Quartic.** A cut on $A$ has no axis pole by the spoke or rail fraction and the factor $1-\rho$ on a marked parallel spoke. For a boundary on $C$ the $x$ residue is a polynomial in $1/(1+H)$ divided by $(1+H)^2$. No other middle marking occurs.

These estimates apply equally to a derivative of $F$ evaluated at the mean. [predict](reduce.py) extracts both simple coefficients on both axes before evaluating the double integral.

## 3. Integrate the surviving residues

In the fan with middle cut and an $x$ pole the integral over $y$ is $\log(1+x+Y)-\log(1+x)$. Its constant at $x=0$ gives $\log X\log(1+Y)$, cancelled by the lower path moment. What remains is
$$
 \int_0^X\frac{\log(1+x/(1+Y))-\log(1+x)}x\,dx
 =\operatorname{Li}_2(-X)-\operatorname{Li}_2(-X/(1+Y)).
$$
With $X=Y=1/2$ this is `fan`. The opposite axis gives the same number.

For the fan rail the short rectangle ends at $x=1/2$, the contact at $x=1$. Subtract the value at $y=0$ for the free path, again cancelling its $\log Y$ term. The extra strip with the contact sign gives
$$
 \int_{1/2}^1\left(
 \frac{\log(1+1/(2x))}{x}
 -
 \frac{\log(1+1/(2(1+x)))}{1+x}\right)dx
 =
 \left[\operatorname{Li}_2(-1/(2x))-\operatorname{Li}_2(-1/(2(1+x)))\right]_{1/2}^1 .
$$
This is `rail`. For the cubic bubble the contact extends $x$ from $1/3$ to $1/2$. The cut path has no lower dressing, and its entire pole term is supported on the strip. With $Y=1$ it gives
$$
 -\int_{1/3}^{1/2}\!\frac{dx}x
   \int_0^1\frac{dy}{(x+y)(1+x+y)}
 =
 -\left[\operatorname{Li}_2(-1/x)-\log2\log x
             +\operatorname{Li}_2(-x/2)-\operatorname{Li}_2(-x)\right]_{1/3}^{1/2}.
$$
This is `bubble`. Thus the last three columns are fixed before integration of the rational remainders.

## 4. Independent evaluation of the constants

[rectangle.py](rectangle.py) uses the original monomials. It integrates in one variable by partial fractions, then integrates powers times optional logs in the other. For example the primitive of $\log(x+s)/(x+t)$ at $s>t$ is
$$
 \log(s-t)\log(x+t)-\operatorname{Li}_2(-(x+t)/(s-t)).
$$
For $s<t$ it is $\log^2(x+t)/2+\operatorname{Li}_2((t-s)/(x+t))$. At $s=t$ keep only the square. For all other powers integrate by parts, retaining the constant coefficient of the lower Taylor expansion even when a prefactor has negative power. The identities
$$
 \operatorname{Li}_2(-x)=-\operatorname{Li}_2(x/(1+x))-\tfrac12\log^2(1+x),
 \quad
 \operatorname{Li}_2(x)+\operatorname{Li}_2(1-x)=\tfrac{\pi^2}{6}-\log x\log(1-x)
$$
follow by differentiation and the values at zero and one, on $x>0$ and $0<x<1$ respectively. The [4,302 tests](check.log) require exact agreement after reversing the order of integration and matching the three residue predictions, retaining rational coefficients of each log product and dilogarithm separately.
